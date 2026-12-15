# -*- coding: utf-8 -*-
"""Parallel runner for the pristine original deepmass core (equivalence baseline)."""
from __future__ import annotations

import argparse
import gzip
import os
import pickle
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
_legacy_env = os.environ.get("DEEPMASS_LEGACY_CHECKOUT", "")
LEGACY = Path(_legacy_env) if _legacy_env else None


def _worker(polarity, spectra, output_dir, data_dir, model_dir):
    os.chdir(str(LEGACY))
    if str(LEGACY) not in sys.path:
        sys.path.insert(0, str(LEGACY))
    import numpy as np
    import pandas as pd
    from gensim.models import Word2Vec
    from deepmass.io.hnsw import load_index

    import core.pycdk as pycdk

    def canonical(formula):
        factory = pycdk.cdk.config.Isotopes.getInstance()
        items = []
        for isotope in formula.isotopes():
            major = factory.getMajorIsotope(isotope.getSymbol())
            if major is not None:
                items.append((int(major.getAtomicNumber()), float(major.getExactMass()),
                              int(formula.getIsotopeCount(isotope))))
        items.sort(key=lambda item: item[0])
        return sum(mass * count for _, mass, count in items)

    def formula_mass(string):
        return canonical(pycdk.FormulaFromString(string))

    def mol_mass(mol):
        formula = pycdk.cdk.tools.manipulator.MolecularFormulaManipulator.getMolecularFormula(mol)
        return canonical(formula)

    pycdk.getFormulaExactMass = formula_mass
    pycdk.getMolExactMass = mol_mass
    import core.annotating.formula as formula_module
    formula_module.getFormulaExactMass = formula_mass
    import core.main as core_main
    core_main.search_from_pubchem = lambda s, ppm=10: s
    from core.main import identify_unknown

    data = Path(data_dir)
    model_path = Path(model_dir)
    database = pd.read_csv(data / "DeepMassStructureDB-v1.1.csv.gz")
    model = Word2Vec.load(str(model_path / f"Ms2Vec_allGNPS{polarity}.hdf5"))
    index = load_index(data / f"references_index_{polarity}_spec2vec.bin.gz",
                       dim=300)
    with gzip.open(data / f"references_spectrums_{polarity}.pickle.gz", "rb") as fh:
        references = np.array(pickle.load(fh))

    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    n_ok = 0
    failures = []
    for s in spectra:
        try:
            annotated = identify_unknown(s, index, model, references, database)
            name = re.sub(r"[^ \w+]", "", str(annotated.metadata.get("compound_name", "Unknown")))
            annotation = annotated.get("annotation")
            if annotation is None:
                annotation = pd.DataFrame(columns=["Title", "MolecularFormula",
                                                   "CanonicalSMILES", "InChIKey"])
            annotation.to_csv(out / f"{name}.csv")
            n_ok += 1
        except Exception as exc:
            failures.append(str(exc))
    return {"polarity": polarity, "n": len(spectra), "ok": n_ok,
            "failures": failures[:5]}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--data-dir", default=str(ROOT / "data" / "nist"))
    ap.add_argument("--model-dir", default=str(ROOT / "model"))
    ap.add_argument("--limit", type=int, default=None)
    args = ap.parse_args(argv)
    if LEGACY is None or not LEGACY.is_dir():
        ap.error("set DEEPMASS_LEGACY_CHECKOUT to the original DeepMASS checkout")

    from deepmass.identification.engine import polarity_of
    from deepmass.io.loaders import load_from_files

    spectra = load_from_files([args.input])
    if args.limit:
        spectra = spectra[: args.limit]
    by_pol = {"positive": [], "negative": []}
    for s in spectra:
        by_pol[polarity_of(s)].append(s)
    pols = [p for p in ("positive", "negative") if by_pol[p]]
    per_pol = max(1, args.workers // max(1, len(pols)))
    tasks = []
    for pol in pols:
        items = by_pol[pol]
        n_chunks = min(per_pol, len(items))
        for j in range(n_chunks):
            tasks.append((pol, items[j::n_chunks]))
    print(f"loaded {len(spectra)} spectra; {len(tasks)} tasks", flush=True)

    t0 = time.time()
    results = []
    with ProcessPoolExecutor(max_workers=len(tasks)) as pool:
        futures = [pool.submit(_worker, pol, chunk, args.output,
                               args.data_dir, args.model_dir)
                   for pol, chunk in tasks]
        for future in as_completed(futures):
            result = future.result()
            results.append(result)
            print(f"  {result['polarity']}: {result['ok']}/{result['n']} "
                  f"({time.time()-t0:.0f}s)", flush=True)
    print(f"done: {sum(r['ok'] for r in results)}/{len(spectra)} "
          f"({time.time()-t0:.0f}s)", flush=True)
    return 0


if __name__ == "__main__":
    # Running the pristine GUI core needs a JVM; provide JAVA_HOME externally.
    raise SystemExit(main())
