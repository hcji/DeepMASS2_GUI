# -*- coding: utf-8 -*-
"""Run the pristine original deepmass core for an equivalence check.

This helper is intentionally a separate process: it inserts the original
checkout on ``sys.path`` and uses its ``core`` package.
"""
from __future__ import annotations

import argparse
import gzip
import os
import pickle
import re
from pathlib import Path

import numpy as np
import pandas as pd


def sanitize(name: str) -> str:
    return re.sub(r'[^ \w+]', '', str(name))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--checkout",
                    default=os.environ.get("DEEPMASS_LEGACY_CHECKOUT",
                                           "legacy_checkout_unset"))
    ap.add_argument("--data", required=True)
    ap.add_argument("--model", required=True)
    ap.add_argument("--input", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--limit", type=int, default=2)
    args = ap.parse_args()

    checkout = Path(args.checkout).resolve()
    project = Path(__file__).resolve().parents[1]
    os.chdir(checkout)
    import sys
    sys.path.insert(0, str(checkout))
    sys.path.insert(0, str(project))

    from gensim.models import Word2Vec
    from deepmass.io.hnsw import load_index

    # Make the original CDK formula mass deterministic (same canonical
    # atomic-number-order sum as the refactored core).  Without this, CDK's
    # HashMap iteration order changes the last ULP between JVM processes.
    import core.pycdk as pycdk

    def _canonical(formula):
        factory = pycdk.cdk.config.Isotopes.getInstance()
        items = []
        for isotope in formula.isotopes():
            major = factory.getMajorIsotope(isotope.getSymbol())
            if major is not None:
                items.append((int(major.getAtomicNumber()),
                              float(major.getExactMass()),
                              int(formula.getIsotopeCount(isotope))))
        items.sort(key=lambda item: item[0])
        return sum(mass * count for _, mass, count in items)

    def get_formula_exact_mass(string):
        return _canonical(pycdk.FormulaFromString(string))

    def get_mol_exact_mass(mol):
        formula = pycdk.cdk.tools.manipulator.MolecularFormulaManipulator.getMolecularFormula(mol)
        return _canonical(formula)

    pycdk.getFormulaExactMass = get_formula_exact_mass
    pycdk.getMolExactMass = get_mol_exact_mass
    import core.annotating.formula as formula_module
    formula_module.getFormulaExactMass = get_formula_exact_mass

    from core.importing.load_from_files import load_from_files
    import core.main as core_main

    # The refactored CLI is offline by default; disable the original PubChem
    # fallback so the comparison exercises the same deterministic path.
    core_main.search_from_pubchem = lambda s, ppm=10: s
    from core.main import identify_unknown

    data = Path(args.data)
    model_dir = Path(args.model)
    database = pd.read_csv(data / "DeepMassStructureDB-v1.1.csv.gz")
    resources = {}
    for polarity, dim in (("positive", 300), ("negative", 300)):
        model = Word2Vec.load(str(model_dir / f"Ms2Vec_allGNPS{polarity}.hdf5"))
        index = load_index(data / f"references_index_{polarity}_spec2vec.bin.gz",
                           dim=dim)
        with gzip.open(data / f"references_spectrums_{polarity}.pickle.gz", "rb") as fh:
            references = np.array(pickle.load(fh))
        resources[polarity] = (index, model, references)

    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)
    spectra = load_from_files([args.input])[: args.limit]
    for s in spectra:
        polarity = "negative" if "negative" in str(
            (s.metadata or {}).get("ionmode", "")).lower() else "positive"
        p, model, references = resources[polarity]
        annotated = identify_unknown(s, p, model, references, database)
        name = sanitize(annotated.metadata.get("compound_name", "Unknown"))
        annotation = annotated.get("annotation")
        if annotation is None:
            annotation = pd.DataFrame(columns=["Title", "MolecularFormula",
                                               "CanonicalSMILES", "InChIKey"])
        annotation.to_csv(out / f"{name}.csv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
