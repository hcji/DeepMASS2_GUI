# -*- coding: utf-8 -*-
"""Parallel identification for large evaluation sets.

Splits the spectra by polarity and evenly across worker processes; each worker
loads only the reference assets it needs and writes the usual one-CSV-per-
spectrum output.  Results are identical to the serial CLI for the same mode.
"""
from __future__ import annotations

import argparse
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def _worker(polarity: str, spectra, output_dir: str, mechanism: bool,
            data_dir: str | None, model_dir: str | None) -> dict:
    from deepmass.identification.batch import _save_one, sanitize_name
    from deepmass.identification.engine import identify_spectrum, load_resources

    resources = load_resources(polarities=(polarity,), data_dir=data_dir,
                               model_dir=model_dir, verbose=False)
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    n_ok = 0
    failures = []
    for i, s in enumerate(spectra, 1):
        try:
            annotated = identify_spectrum(s, resources, mechanism=mechanism,
                                          allow_pubchem=False)
            name = sanitize_name(annotated.metadata.get("compound_name", f"Unknown_{i}"))
            _save_one(annotated, out / f"{name}.csv")
            n_ok += 1
        except Exception as exc:
            failures.append((i, str(exc)))
    return {"polarity": polarity, "n": len(spectra), "ok": n_ok,
            "failures": failures[:5]}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--mechanism", action="store_true", default=True,
                    help="Mechanism scoring (default)")
    ap.add_argument("--legacy", action="store_true",
                    help="original DeepMASS ranking")
    ap.add_argument("--data-dir", default=None)
    ap.add_argument("--model-dir", default=None)
    ap.add_argument("--limit", type=int, default=None)
    args = ap.parse_args(argv)

    from deepmass.identification.engine import polarity_of
    from deepmass.io.loaders import load_from_files

    spectra = load_from_files([args.input])
    if args.limit:
        spectra = spectra[: args.limit]
    by_pol = {"positive": [], "negative": []}
    for s in spectra:
        by_pol[polarity_of(s)].append(s)
    print(f"loaded {len(spectra)} spectra: "
          f"{len(by_pol['positive'])} positive / {len(by_pol['negative'])} negative",
          flush=True)

    # At least one worker per polarity that has spectra; split the budget.
    pols = [p for p in ("positive", "negative") if by_pol[p]]
    per_pol = max(1, args.workers // max(1, len(pols)))
    tasks = []
    for pol in pols:
        items = by_pol[pol]
        n_chunks = min(per_pol, len(items))
        for j in range(n_chunks):
            chunk = items[j::n_chunks]
            tasks.append((pol, chunk))
    print(f"starting {len(tasks)} worker tasks "
          f"({', '.join(f'{p}:{len(by_pol[p])}' for p in pols)})", flush=True)

    t0 = time.time()
    results = []
    with ProcessPoolExecutor(max_workers=len(tasks)) as pool:
        futures = [pool.submit(_worker, pol, chunk, args.output, (not args.legacy),
                               args.data_dir, args.model_dir)
                   for pol, chunk in tasks]
        for future in as_completed(futures):
            result = future.result()
            results.append(result)
            print(f"  worker {result['polarity']}: {result['ok']}/{result['n']} "
                  f"({time.time()-t0:.0f}s)", flush=True)
    failures = sum(len(r["failures"]) for r in results)
    print(f"done: {sum(r['ok'] for r in results)}/{len(spectra)} saved, "
          f"{failures} failures, {time.time()-t0:.0f}s", flush=True)
    return 0 if failures == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
