# -*- coding: utf-8 -*-
"""Equivalence tests: the refactored core must reproduce the GUI exactly."""
from __future__ import annotations

import copy
import filecmp
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "nist"
MODEL = ROOT / "model"
EXAMPLE = ROOT / "examples" / "all_casmi" / "all_casmi.mgf"
LEGACY = Path(os.environ.get("DEEPMASS_LEGACY_CHECKOUT", "legacy_checkout_unset"))
JAVA = os.environ.get("JAVA_HOME") or shutil.which("java")

pytestmark = pytest.mark.skipif(
    not (EXAMPLE.exists() and (DATA / "DeepMassStructureDB-v1.1.csv.gz").exists()
         and (MODEL / "Ms2Vec_allGNPSnegative.hdf5").exists()),
    reason="reference data/models are not installed",
)


def _run(cmd, cwd=ROOT, env=None):
    environment = os.environ.copy()
    environment.update(env or {})
    result = subprocess.run(cmd, cwd=str(cwd), env=environment,
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stderr[-4000:]
    return result


@pytest.mark.skipif(not LEGACY.exists(), reason="original checkout is not available")
@pytest.mark.skipif(not JAVA, reason="a JVM is required to run the original GUI baseline")
def test_legacy_identify_byte_identical(tmp_path):
    legacy_out = tmp_path / "legacy"
    new_out = tmp_path / "new"
    _run([sys.executable, str(ROOT / "tests" / "run_legacy_baseline.py"),
          "--checkout", str(LEGACY),
          "--data", str(DATA), "--model", str(MODEL), "--input", str(EXAMPLE),
          "--output", str(legacy_out), "--limit", "2"])
    _run([sys.executable, "-m", "deepmass.cli", "identify", "--input", str(EXAMPLE),
          "--output", str(new_out), "--limit", "2", "--quiet",
          "--polarity", "both", "--legacy"])
    legacy_files = sorted(legacy_out.glob("*.csv"))
    new_files = sorted(new_out.glob("*.csv"))
    assert legacy_files, "legacy run produced no CSV"
    assert len(legacy_files) == len(new_files)
    for old, new in zip(legacy_files, new_files):
        assert old.name == new.name
        assert filecmp.cmp(old, new, shallow=False), f"CSV differs: {old.name}"


def test_mechanism_preserves_base_score(tmp_path):
    """mechanism mode must keep the legacy base score in an audit column."""
    from deepmass.identification.engine import identify_spectrum, load_resources
    from deepmass.io.loaders import load_from_files

    s = load_from_files([str(EXAMPLE)])[0]
    resources = load_resources(polarities=("negative",), verbose=False)
    legacy = identify_spectrum(copy.deepcopy(s), resources, mechanism=False,
                               allow_pubchem=False)
    mech = identify_spectrum(copy.deepcopy(s), resources, mechanism=True,
                             allow_pubchem=False)
    legacy_ann = legacy.get("annotation")
    mech_ann = mech.get("annotation")
    assert mech_ann is not None
    for column in ("Base Structure Score", "Mechanism Multiplier",
                   "Mechanism Loss Coverage",
                   "Mechanism Observed Fraction", "Mechanism IDF Coverage",
                   "Mechanism Spectral Cosine",
                   "Mechanism Fragmine Score", "Mechanism Ref Agreement",
                   "Mechanism Scaffold Support", "Mechanism Scaffold Penalty",
                   "Mechanism Evidence Score", "Base DeepMASS_raw"):
        assert column in mech_ann.columns
    assert not any("Mined" in column or "Analog" in column for column in mech_ann.columns)
    # The base score is independent of the mechanism multiplier.
    merged = mech_ann.merge(legacy_ann[["InChIKey", "Structure Score"]],
                            on="InChIKey", suffixes=("", "_legacy"))
    assert len(merged) == len(mech_ann)
    assert (merged["Base Structure Score"] - merged["Structure Score_legacy"]).abs().max() < 1e-12


def test_python_isotope_tools():
    from deepmass.chemistry.isotopes import (
        formula_exact_mass,
        isotope_pattern,
        isotope_similarity,
    )

    assert abs(formula_exact_mass("C6H12O6") - 180.06338810399998) < 1e-12
    pattern = isotope_pattern("C6H12O6", 0.001)
    assert pattern.shape == (6, 2)
    assert abs(pattern[0, 0] - 180.06338810399998) < 1e-9
    assert abs(pattern[0, 1] - 1.0) < 1e-12
    assert isotope_similarity(pattern, pattern, 10) > 0.999999


def test_fragment_generator_ethanol():
    from deepmass.fragmentation.generator import generate

    ions = generate("CCO", "positive", 47.0497, "C2H6O")
    assert ions
    assert all(30.0 <= ion["mz"] <= 47.55 for ion in ions)
    assert any(ion["origin_single"] for ion in ions)
    # MS-DIAL HR/EE and MetFrag BDE are no longer placeholder zeros/constants.
    assert any(ion["hr_avail"] and ion["hr_likelihood"] > 0 for ion in ions)
    assert any(ion["cut_bde_energy"] > 0 for ion in ions)


def test_insilico_fragment_rules():
    from deepmass.fragmentation.insilico import (
        bde_lookup,
        fragment_plausibility,
        hydrogen_rearrangement_penalty,
    )
    from deepmass.fragmentation.generator import generate

    assert bde_lookup("C", "C", 2.0, False) == 612.0
    assert bde_lookup("Cl", "C", 1.0, False) == 338.0
    # Positive-mode parity is the effective MS-DIAL rule.
    assert hydrogen_rearrangement_penalty(1, ("C",), "positive")[0] == 1.0
    assert hydrogen_rearrangement_penalty(2, ("C",), "positive")[0] == 0.2
    ions = generate("CC(=O)Oc1ccccc1C(=O)O", "positive", 181.0495, "C9H8O4")
    scores = [fragment_plausibility(ion) for ion in ions]
    assert scores and all(0.01 <= value <= 1.0 for value in scores)


def test_agent_kb_retrieval():
    from deepmass.explain.kb import get_kb

    kb = get_kb()
    if not kb.available:
        pytest.skip("knowledge base has not been built")
    docs = kb.retrieve("positive flavonoid neutral loss H2O fragment m/z 153",
                       loss_masses=[18.0106], frag_mzs=[153.018], top_k=5)
    assert docs
    assert all("text" in doc and len(doc["text"]) > 20 for doc in docs)
