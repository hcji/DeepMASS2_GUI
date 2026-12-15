# -*- coding: utf-8 -*-
"""Evaluate DeepMASS-style ranking CSV folders against challenge labels.

Protocol (same for every system):
  * one CSV per challenge, candidates in any order, columns include InChIKey
    and a score column (default ``Consensus Score``);
  * true structure = first 14 characters of ``True Inchikey2D``;
  * rank = 1-based position after stable descending sort by the score;
  * a challenge with no candidate table, or whose true key is absent, is
    counted as wrong (rank = inf);
  * top-k accuracy = fraction of all labelled challenges with rank <= k;
    metrics on the ``true present`` subset are reported separately.
"""
from __future__ import annotations

import argparse
import glob
import json
import math
import os
from pathlib import Path

import numpy as np
import pandas as pd


def _key(value) -> str:
    text = "" if value is None else str(value)
    return text.split("-")[0][:14]


def _ranking_score(df: pd.DataFrame, score_column: str, score_mode: str):
    if score_mode == "base-consensus":
        raw = df["Base DeepMASS_raw"].astype(float)
        base = raw / (raw.max() or 1.0)
        formula = (df["Formula Score"].astype(float)
                   if "Formula Score" in df.columns else 1.0)
        return 0.3 * formula + 0.7 * base
    if score_mode == "structure-consensus":
        structure = df["Structure Score"].astype(float)
        formula = (df["Formula Score"].astype(float)
                   if "Formula Score" in df.columns else 1.0)
        return 0.3 * formula + 0.7 * structure
    return df[score_column]


def evaluate(results_dir: str | Path, labels_csv: str | Path,
             score_column: str = "Consensus Score",
             labels_score_column: str | None = None,
             score_mode: str = "column") -> dict:
    results_dir = Path(results_dir)
    labels = pd.read_csv(labels_csv)
    if "Challenge" not in labels.columns:
        raise ValueError(f"labels must contain Challenge: {labels_csv}")
    if "True Inchikey2D" not in labels.columns:
        raise ValueError(f"labels must contain True Inchikey2D: {labels_csv}")

    rows = []
    for _, label in labels.iterrows():
        challenge = str(label["Challenge"])
        true = _key(label["True Inchikey2D"])
        path = results_dir / f"{challenge}.csv"
        rank = math.inf
        n_candidates = 0
        top1_key = ""
        if path.exists():
            try:
                df = pd.read_csv(path)
            except Exception:
                df = pd.DataFrame()
            if not df.empty and "InChIKey" in df.columns:
                n_candidates = len(df)
                if score_mode != "column" and not {
                        "Base DeepMASS_raw", "Formula Score", "Structure Score"
                }.issubset(df.columns):
                    score_mode_effective = "column"
                else:
                    score_mode_effective = score_mode
                if score_mode_effective != "column":
                    df = df.assign(_score=_ranking_score(df, score_column,
                                                         score_mode_effective))
                    sort_col = "_score"
                elif score_column in df.columns:
                    sort_col = score_column
                elif "Structure Score" in df.columns:
                    sort_col = "Structure Score"
                elif "DeepMASS_raw" in df.columns:
                    sort_col = "DeepMASS_raw"
                else:
                    sort_col = df.columns[-1]
                ordered = df.sort_values(sort_col, ascending=False, kind="mergesort")
                keys = [_key(k) for k in ordered["InChIKey"]]
                if keys:
                    top1_key = keys[0]
                if true in keys:
                    rank = keys.index(true) + 1
        rows.append({
            "Challenge": challenge,
            "true": true,
            "n_candidates": n_candidates,
            "true_present": bool(np.isfinite(rank)),
            "rank": rank,
            "top1_key": top1_key,
            "historical": (float(label[labels_score_column])
                           if labels_score_column and labels_score_column in labels.columns
                           and str(label[labels_score_column]) not in ("", "inf", "nan")
                           else None),
        })

    d = pd.DataFrame(rows)
    inf_rank = d["rank"].replace([np.inf], 1e9)

    def metrics(frame, ranks):
        n = len(frame)
        if n == 0:
            return {"n": 0, "top1": None, "top5": None, "top10": None, "mrr": None}
        return {
            "n": n,
            "top1": float((ranks <= 1).mean()),
            "top5": float((ranks <= 5).mean()),
            "top10": float((ranks <= 10).mean()),
            "mrr": float((1.0 / np.maximum(ranks, 1)).mean()),
        }

    out = {
        "results_dir": str(results_dir),
        "labels": str(labels_csv),
        "score_column": score_column,
        "score_mode": score_mode,
        "all": metrics(d, inf_rank),
        "true_present": metrics(d[d["true_present"]], inf_rank[d["true_present"]]),
        "n_true_present": int(d["true_present"].sum()),
        "n_candidates_total": int(d["n_candidates"].sum()),
        "per_challenge": d,
    }
    if labels_score_column and labels_score_column in labels.columns:
        hist = []
        for value in labels[labels_score_column]:
            try:
                hist.append(float(value))
            except Exception:
                hist.append(math.inf)
        hist = np.asarray(hist)
        out["historical"] = {
            "n": int(len(hist)),
            "top1": float((hist <= 1).mean()),
            "top5": float((hist <= 5).mean()),
            "top10": float((hist <= 10).mean()),
            "mrr": float((1.0 / np.maximum(hist, 1)).mean()),
        }
    return out


def _print(name: str, payload: dict) -> None:
    print(f"\n=== {name} ===")
    for subset in ("all", "true_present"):
        m = payload[subset]
        if not m["n"]:
            continue
        print(f"  {subset:12s} n={m['n']:4d}  "
              f"top1={m['top1']:.4f}  top5={m['top5']:.4f}  "
              f"top10={m['top10']:.4f}  MRR={m['mrr']:.4f}")
    if "historical" in payload:
        m = payload["historical"]
        print(f"  historical   n={m['n']:4d}  top1={m['top1']:.4f}  "
              f"top5={m['top5']:.4f}  top10={m['top10']:.4f}  MRR={m['mrr']:.4f}")
    print(f"  true present: {payload['n_true_present']} / {payload['all']['n']}; "
          f"candidates: {payload['n_candidates_total']}")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results", required=True, nargs="+",
                    help="one or more result directories (challenge_*.csv)")
    ap.add_argument("--labels", required=True)
    ap.add_argument("--score-column", default="Consensus Score")
    ap.add_argument("--score-mode", choices=["column", "base-consensus",
                                             "structure-consensus"],
                    default="column")
    ap.add_argument("--labels-score-column", default="DeepMASS Ranking")
    ap.add_argument("--name", default=None)
    ap.add_argument("--out", default=None, help="optional JSON path")
    ap.add_argument("--per-challenge-out", default=None)
    args = ap.parse_args(argv)

    payloads = {}
    for directory in args.results:
        payload = evaluate(directory, args.labels, args.score_column,
                           args.labels_score_column, args.score_mode)
        name = args.name or Path(directory).name
        payloads[name] = payload
        _print(name, payload)
        if args.per_challenge_out:
            out_dir = Path(args.per_challenge_out)
            out_dir.mkdir(parents=True, exist_ok=True)
            payload["per_challenge"].to_csv(out_dir / f"{name}.csv", index=False)
    if args.out:
        slim = {}
        for name, payload in payloads.items():
            slim[name] = {k: v for k, v in payload.items() if k != "per_challenge"}
        Path(args.out).write_text(json.dumps(slim, ensure_ascii=False, indent=2),
                                  encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
