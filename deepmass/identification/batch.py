# -*- coding: utf-8 -*-
"""Batch identification with the original GUI's file/CSV conventions."""
from __future__ import annotations

import json
import re
import time
from pathlib import Path

import pandas as pd

from deepmass.identification.engine import (DeepMASSResources, identify_spectrum,
                                            polarity_of)
from deepmass.io.loaders import load_from_files

EMPTY_COLUMNS = ['Title', 'MolecularFormula', 'CanonicalSMILES', 'InChIKey']


def sanitize_name(name: str) -> str:
    """Same filename rule as the GUI save button."""
    return re.sub(r'[^ \w+]', '', str(name))


def _save_one(spectrum, path: Path) -> None:
    annotation = spectrum.get('annotation')
    if annotation is None:
        annotation = pd.DataFrame(columns=EMPTY_COLUMNS)
    annotation.to_csv(path)


def identify_files(files, resources: DeepMASSResources, *,
                   mechanism: bool = False,
                   allow_pubchem: bool = True,
                   output_dir: str | Path | None = None,
                   progress: bool = True,
                   on_error: str = "raise"):
    """Identify spectra from MGF/MSP/MAT files.

    Returns a list of annotated spectra.  When ``output_dir`` is given, one CSV
    per spectrum is written with the GUI's filename and column layout.
    """
    spectra = load_from_files([str(f) for f in files])
    results = []
    out = Path(output_dir) if output_dir else None
    if out is not None:
        out.mkdir(parents=True, exist_ok=True)

    t0 = time.time()
    for i, s in enumerate(spectra, 1):
        try:
            annotated = identify_spectrum(s, resources, mechanism=mechanism,
                                          allow_pubchem=allow_pubchem)
        except Exception as exc:
            if on_error == "skip":
                print(f"[identify] {i}/{len(spectra)} failed: {exc}", flush=True)
                continue
            raise
        results.append(annotated)
        if out is not None:
            name = sanitize_name(annotated.metadata.get('compound_name', f'Unknown_{i}'))
            _save_one(annotated, out / f"{name}.csv")
        if progress and (i == 1 or i % 10 == 0 or i == len(spectra)):
            print(f"[identify] {i}/{len(spectra)}  {time.time()-t0:.1f}s", flush=True)

    if out is not None:
        summary = {
            "n_spectra": len(spectra),
            "n_results": len(results),
            "mechanism": bool(mechanism),
            "allow_pubchem": bool(allow_pubchem),
            "seconds": round(time.time() - t0, 2),
            "polarities": sorted({polarity_of(s) for s in spectra}),
        }
        (out / "_run.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2),
                                       encoding="utf-8")
    return results


def identify_dataframe(spectra, resources: DeepMASSResources, *,
                       mechanism: bool = False,
                       allow_pubchem: bool = True):
    """Identify an in-memory list of spectra (no file output)."""
    return [identify_spectrum(s, resources, mechanism=mechanism,
                              allow_pubchem=allow_pubchem) for s in spectra]
