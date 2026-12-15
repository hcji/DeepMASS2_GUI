# -*- coding: utf-8 -*-
"""Summarise all CASMI / Anticancer evaluation runs into one table."""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
from evaluate_rankings import evaluate

ROOT = Path(__file__).resolve().parents[1]
EVAL = ROOT / "eval_runs"
EXAMPLE_ROOT = Path(os.environ.get("DEEPMASS_EXAMPLE_ROOT",
                                   str(ROOT / "examples")))
CASMI_LABELS = EXAMPLE_ROOT / "CASMI" / "ranking_result.csv"
ANTI_LABELS = EXAMPLE_ROOT / "Anticancer" / "ranking_result.csv"

SYSTEMS = {
    "CASMI": [
        ("Original GUI", EVAL / "gui_casmi", "Consensus Score", "column"),
        ("Migrated legacy", EVAL / "migrated_legacy_casmi", "Consensus Score", "column"),
        ("Migrated mechanism (F data)", EVAL / "migrated_mechanism_casmi", "Consensus Score", "column"),
        ("deepmass base (开源版)", EVAL / "d3_casmi", "Consensus Score", "base-consensus"),
        ("deepmass mechanism (开源版)", EVAL / "d3_casmi", "Consensus Score", "column"),
        ("Migrated mechanism (D3 data)", EVAL / "migrated_mech_d3data_casmi", "Consensus Score", "column"),
    ],
    "Anticancer": [
        ("Original GUI", EVAL / "gui_anticancer", "Consensus Score", "column"),
        ("Migrated legacy", EVAL / "migrated_legacy_anticancer", "Consensus Score", "column"),
        ("Migrated mechanism (F data)", EVAL / "migrated_mechanism_anticancer", "Consensus Score", "column"),
        ("deepmass base (开源版)", EVAL / "d3_anticancer", "Consensus Score", "base-consensus"),
        ("deepmass mechanism (开源版)", EVAL / "d3_anticancer", "Consensus Score", "column"),
        ("Migrated mechanism (D3 data)", EVAL / "migrated_mech_d3data_anticancer", "Consensus Score", "column"),
    ],
}


def main() -> int:
    records = []
    detail = {}
    for dataset, entries in SYSTEMS.items():
        labels = CASMI_LABELS if dataset == "CASMI" else ANTI_LABELS
        for name, directory, column, mode in entries:
            payload = evaluate(directory, labels, column, "DeepMASS Ranking", mode)
            for subset in ("all", "true_present"):
                m = payload[subset]
                records.append({
                    "dataset": dataset, "system": name, "subset": subset,
                    "n": m["n"], "top1": m["top1"], "top5": m["top5"],
                    "top10": m["top10"], "mrr": m["mrr"],
                    "true_present": payload["n_true_present"],
                    "candidates": payload["n_candidates_total"],
                })
            detail[f"{dataset}:{name}"] = {
                "all": payload["all"], "true_present": payload["true_present"],
                "historical": payload.get("historical"),
                "n_true_present": payload["n_true_present"],
                "n_candidates_total": payload["n_candidates_total"],
            }
    table = pd.DataFrame(records)
    table.to_csv(EVAL / "metrics_summary.csv", index=False)
    (EVAL / "metrics_summary.json").write_text(
        json.dumps(detail, ensure_ascii=False, indent=2), encoding="utf-8")
    print(table.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
