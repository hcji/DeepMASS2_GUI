# -*- coding: utf-8 -*-
"""SpecMatching spectral matching.

Implements the deepmass spectral-matching workflow without the SpecSNR
confidence layer: candidates are retrieved from the shared structure database,
references are restricted to a +/-0.05 Da precursor window, and each compound is
scored by its best ms_entropy entropy similarity in that window.  Formula
scoring, the 0.3/0.7 consensus score and the output candidate ordering follow
the reference spectral-matching implementation.

SpecSNR-specific outputs (SNR, P-value, Confidence) and scoring modes that
depend on the vendored SpecSNR module are intentionally not included.
"""
from __future__ import annotations

from typing import Sequence

import numpy as np
import pandas as pd

from deepmass.chemistry.candidates import search_from_database, search_from_pubchem
from deepmass.chemistry.formula import calc_formula_score

SCORE_COLUMN = "SpecMatching Score"
EMPTY_COLUMNS = [
    "Title",
    "MolecularFormula",
    "CanonicalSMILES",
    "InChIKey",
    "Database IDs",
    "Formula Score",
    SCORE_COLUMN,
    "Consensus Score",
]

DEFAULT_SCORING = "entropy"
SUPPORTED_SCORING = ("entropy", "unweighted_entropy")
DEFAULT_TOLERANCE = 0.02
PRECURSOR_WINDOW_DA = 0.05


def _peaks_array(spectrum) -> np.ndarray:
    peaks = getattr(spectrum, "peaks", None)
    if peaks is None and isinstance(spectrum, dict):
        peaks = spectrum.get("peaks")
    if peaks is None:
        return np.empty((0, 2), dtype=np.float32)
    mz = getattr(peaks, "mz", None)
    intensities = getattr(peaks, "intensities", None)
    if mz is not None and intensities is not None:
        arr = np.column_stack(
            (np.asarray(mz, dtype=np.float32),
             np.asarray(intensities, dtype=np.float32))
        )
    else:
        arr = np.asarray(peaks, dtype=np.float32)
    if arr.ndim != 2 or arr.shape[1] < 2:
        return np.empty((0, 2), dtype=np.float32)
    arr = arr[:, :2]
    arr = arr[np.isfinite(arr).all(axis=1)]
    return arr.astype(np.float32, copy=False)


def _metadata(spectrum) -> dict:
    if hasattr(spectrum, "metadata"):
        return spectrum.metadata or {}
    if isinstance(spectrum, dict):
        return spectrum
    return {}


def _inchikey14(value) -> str:
    if value is None:
        return ""
    text = str(value).strip()
    return text[:14] if text and text.lower() != "nan" else ""


def _precursor_mz(ref) -> float:
    try:
        return float(_metadata(ref).get("precursor_mz", np.inf))
    except (TypeError, ValueError):
        return float(np.inf)


def _score_references(
    query_peaks: np.ndarray,
    references: Sequence,
    tolerance: float,
    scoring_mode: str,
) -> list[tuple[float, str, object]]:
    """Return ``(score, inchikey14, reference_spectrum)`` in reference order."""
    if query_peaks.size == 0 or not references:
        return []

    try:
        import ms_entropy
    except ImportError as exc:  # pragma: no cover - dependency guard
        raise RuntimeError(
            "SpecMatching requires ms_entropy (pip install ms_entropy==1.5.3)"
        ) from exc

    similarity_func = (
        ms_entropy.calculate_entropy_similarity
        if scoring_mode == "entropy"
        else ms_entropy.calculate_unweighted_entropy_similarity
    )

    records: list[tuple[float, str, object]] = []
    for ref in references:
        meta = _metadata(ref)
        key = _inchikey14(meta.get("inchikey"))
        if not key:
            continue
        ref_peaks = _peaks_array(ref)
        if ref_peaks.size == 0:
            continue
        try:
            score = float(similarity_func(
                query_peaks,
                ref_peaks,
                ms2_tolerance_in_da=tolerance,
                clean_spectra=True,
            ))
        except Exception:
            score = 0.0
        if not np.isfinite(score):
            score = 0.0
        score = float(np.clip(score, 0.0, 1.0))
        records.append((score, key, ref))
    return records


def _reference_window(
    precursor: float,
    precursors,
    references: Sequence,
) -> list:
    if precursors is not None:
        precursor_arr = np.asarray(precursors, dtype=np.float64)
        if (len(precursor_arr) == len(references)
                and (len(precursor_arr) < 2
                     or np.all(precursor_arr[:-1] <= precursor_arr[1:]))):
            lo = int(np.searchsorted(
                precursor_arr, precursor - PRECURSOR_WINDOW_DA, side="left"))
            hi = int(np.searchsorted(
                precursor_arr, precursor + PRECURSOR_WINDOW_DA, side="right"))
            return list(references[lo:hi])
    return [
        ref for ref in references
        if abs(_precursor_mz(ref) - precursor) <= PRECURSOR_WINDOW_DA
    ]


def match_spectrum(
    s,
    references: Sequence,
    database: pd.DataFrame,
    precursors: Sequence[float] | None = None,
    *,
    allow_pubchem: bool = False,
    scoring_mode: str = DEFAULT_SCORING,
    tolerance: float = DEFAULT_TOLERANCE,
):
    """Annotate one query spectrum with SpecMatching.

    The reference-list signature matches the reference matching entry point;
    ``precursors`` is optional and, when aligned with ``references``, is used
    only to narrow the +/-0.05 Da window efficiently.
    """
    if scoring_mode not in SUPPORTED_SCORING:
        raise ValueError(
            f"Unsupported scoring mode {scoring_mode!r}; "
            f"use one of {SUPPORTED_SCORING}"
        )
    tolerance = float(max(0.001, min(float(tolerance), 1.0)))

    s = search_from_database(s, database, ppm=50)
    candidate = s.get("annotation")
    if candidate is None and allow_pubchem:
        try:
            s = search_from_pubchem(s, ppm=500)
        except Exception:
            return s
    candidate = s.get("annotation")
    if candidate is None or len(candidate) == 0:
        return s

    meta = s.metadata or {}
    try:
        precursor = float(meta.get("precursor_mz"))
    except (TypeError, ValueError):
        return s
    query_peaks = _peaks_array(s)
    if query_peaks.size == 0:
        return s

    window_refs = _reference_window(precursor, precursors, references)
    ref_records = _score_references(
        query_peaks, window_refs, tolerance=tolerance, scoring_mode=scoring_mode)
    if not ref_records:
        s.set("annotation", pd.DataFrame(columns=EMPTY_COLUMNS))
        return s

    best_score: dict[str, float] = {}
    best_ref: dict[str, object] = {}
    for score, key, ref in ref_records:
        if key not in best_score or score > best_score[key]:
            best_score[key] = score
            best_ref[key] = ref

    candidate = candidate.reset_index(drop=True).copy()
    keys = [_inchikey14(v) for v in candidate.get("InChIKey", [])]
    spectral_scores = np.array(
        [best_score.get(key, 0.0) for key in keys], dtype=np.float64)

    try:
        formula_scores = calc_formula_score(s) or {}
    except Exception:
        formula_scores = {}
    formula_values = np.array(
        [float(formula_scores.get(str(f), 0.0))
         for f in candidate.get("MolecularFormula", [])],
        dtype=np.float64,
    )

    candidate["Formula Score"] = formula_values
    candidate[SCORE_COLUMN] = spectral_scores
    candidate["Consensus Score"] = 0.3 * formula_values + 0.7 * spectral_scores
    order = np.argsort(-spectral_scores, kind="stable")
    candidate = candidate.iloc[order].reset_index(drop=True)
    spectral_scores = spectral_scores[order]
    keys = [keys[i] for i in order]
    candidate = candidate.reindex(columns=EMPTY_COLUMNS)

    ordered_refs = []
    seen = set()
    for key in keys:
        ref = best_ref.get(key)
        if ref is not None and id(ref) not in seen:
            seen.add(id(ref))
            ordered_refs.append(ref)
    if ordered_refs:
        s.set("reference", ordered_refs)

    s.set("match_method", "specmatching")
    s.set("match_scoring", scoring_mode)
    s.set("match_tolerance_da", tolerance)
    s.set("match_top_score",
          float(spectral_scores[0]) if len(spectral_scores) else float("nan"))
    s.set("match_n_candidates", int(len(candidate)))
    s.set("match_n_references", int(len(ref_records)))
    s.set("annotation", candidate)
    return s


def empty_annotation() -> pd.DataFrame:
    return pd.DataFrame(columns=EMPTY_COLUMNS)
