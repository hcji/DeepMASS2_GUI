# -*- coding: utf-8 -*-
"""SpecMatching (ms_entropy) behaviour and SpecSNR-free output checks."""
from __future__ import annotations

import copy

import numpy as np

from deepmass.identification.specmatching import (
    EMPTY_COLUMNS,
    SCORE_COLUMN,
    SUPPORTED_SCORING,
)


def test_specmatching_output_columns_exclude_specsnr():
    assert SCORE_COLUMN == "SpecMatching Score"
    assert "SpecMatching Score" in EMPTY_COLUMNS
    for forbidden in ("SpecSNR Score", "SNR", "P-value", "Confidence"):
        assert forbidden not in EMPTY_COLUMNS
    assert SUPPORTED_SCORING == ("entropy", "unweighted_entropy")


def test_specmatching_scores_reference_query(tmp_path):
    from deepmass.identification.engine import load_resources, match_spectrum_with_resources
    from deepmass.io.spectrum import Spectrum

    resources = load_resources(polarities=("negative",), verbose=False)
    refs = resources.references["negative"]
    ref = refs[150000]
    md = dict(ref.metadata)
    db = resources.database
    row = db[db["InChIkey"].astype(str).str[:14]
             == str(md.get("inchikey"))[:14]]
    if len(row):
        md["formula"] = row.iloc[0]["Formula"]
    query = Spectrum(mz=np.asarray(ref.peaks.mz),
                     intensities=np.asarray(ref.peaks.intensities),
                     metadata=md)

    out = match_spectrum_with_resources(
        copy.deepcopy(query), resources, allow_pubchem=False)
    ann = out.get("annotation")
    assert ann is not None and len(ann) > 0
    assert list(ann.columns) == EMPTY_COLUMNS
    for forbidden in ("SpecSNR Score", "SNR", "P-value", "Confidence"):
        assert forbidden not in ann.columns
    assert np.max(ann[SCORE_COLUMN].to_numpy(dtype=float)) > 0.99
    assert np.allclose(
        ann["Consensus Score"].to_numpy(dtype=float),
        0.3 * ann["Formula Score"].to_numpy(dtype=float)
        + 0.7 * ann[SCORE_COLUMN].to_numpy(dtype=float),
    )
    assert out.get("match_method") == "specmatching"
    assert out.get("match_scoring") == "entropy"
    assert out.get("match_snr") is None
    assert out.get("match_p_value") is None
    assert len(out.get("reference") or []) > 0
