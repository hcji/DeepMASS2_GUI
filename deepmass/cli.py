# -*- coding: utf-8 -*-
"""Unified command-line interface.

Examples
--------
python -m deepmass.cli identify --input examples/all_casmi.mgf --output out
python -m deepmass.cli identify --input query.mgf --output out --mechanism
python -m deepmass.cli specmatching --input query.mgf --output out
python -m deepmass.cli explain --input query.mgf --structure-index 0 --language zh
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


def _add_common(ap):
    ap.add_argument("--data-dir", default=None)
    ap.add_argument("--data-version", choices=["nist", "opensource"], default=None,
                    help="reference library if --data-dir is omitted (default: nist)")
    ap.add_argument("--model-dir", default=None)
    ap.add_argument("--polarity", choices=["positive", "negative", "both"], default="both")


def _data_dir_from_args(args):
    if getattr(args, "data_dir", None):
        return args.data_dir
    version = getattr(args, "data_version", None)
    if version:
        from deepmass.paths import data_version_dir
        return str(data_version_dir(version))
    return None


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="deepmass", description=__doc__)
    sub = ap.add_subparsers(dest="command", required=True)

    ident = sub.add_parser("identify", help="identify spectra in MGF/MSP/MAT files")
    ident.add_argument("--input", required=True, nargs="+")
    ident.add_argument("--output", required=True)
    ident.add_argument("--mechanism", action="store_true", default=True,
                       help="apply the fragmine-based mechanism multiplier (default)")
    ident.add_argument("--legacy", action="store_true",
                       help="use the original DeepMASS ranking without the multiplier")
    ident.add_argument("--online", action="store_true", help="allow PubChem fallback")
    ident.add_argument("--limit", type=int, default=None)
    ident.add_argument("--quiet", action="store_true")
    _add_common(ident)

    match = sub.add_parser(
        "specmatching", aliases=["match"],
        help="SpecMatching spectral matching (ms_entropy method)")
    match.add_argument("--input", required=True, nargs="+")
    match.add_argument("--output", required=True)
    match.add_argument("--online", action="store_true")
    match.add_argument("--limit", type=int, default=None)
    _add_common(match)

    expl = sub.add_parser("explain", help="mechanism evidence and local-LLM explanation")
    expl.add_argument("--input", required=True, help="MGF/MSP/MAT file")
    expl.add_argument("--output", default=None, help="optional JSON output path")
    expl.add_argument("--structure-index", type=int, default=0)
    expl.add_argument("--spectrum-index", type=int, default=0)
    expl.add_argument("--language", choices=["zh", "en"], default="zh")
    expl.add_argument("--regenerate", action="store_true")
    expl.add_argument("--evidence-only", action="store_true")
    expl.add_argument("--no-mechanism", action="store_true",
                      help="use the legacy base score (no mechanism columns)")
    _add_common(expl)

    gui = sub.add_parser("gui", help="launch the PyQt desktop GUI")
    gui.add_argument("--theme", choices=["dark", "light"], default="light")
    gui.add_argument("--lang", choices=["auto", "zh", "en"], default="en",
                     help="GUI language (default: en; auto follows the system)")
    gui.add_argument("--data-version", choices=["nist", "opensource"], default=None,
                     help="reference library (default: nist)")
    gui.add_argument("--no-load", action="store_true",
                     help="open the window without loading reference assets")

    return ap


def cmd_identify(args) -> int:
    from deepmass.identification.batch import (_save_one, identify_files,
                                                sanitize_name)
    from deepmass.identification.engine import identify_spectrum, load_resources
    from deepmass.io.loaders import load_from_files

    if args.limit:
        spectra = load_from_files(args.input)[:args.limit]
    else:
        spectra = None
    polarities = ("positive", "negative") if args.polarity == "both" else (args.polarity,)
    resources = load_resources(polarities=polarities,
                               data_dir=_data_dir_from_args(args),
                               model_dir=args.model_dir)
    if spectra is None:
        results = identify_files(args.input, resources, mechanism=not args.legacy,
                                 allow_pubchem=args.online,
                                 output_dir=args.output, progress=not args.quiet)
    else:
        out = Path(args.output)
        out.mkdir(parents=True, exist_ok=True)
        results = []
        for i, s in enumerate(spectra, 1):
            annotated = identify_spectrum(s, resources, mechanism=not args.legacy,
                                          allow_pubchem=args.online)
            results.append(annotated)
            _save_one(annotated, out / f"{sanitize_name(annotated.metadata.get('compound_name', f'Unknown_{i}'))}.csv")
    print(f"identified {len(results)} spectra -> {args.output}")
    return 0


def cmd_match(args) -> int:
    from deepmass.identification.engine import (load_resources,
                                                match_spectrum_with_resources)
    from deepmass.io.loaders import load_from_files
    from deepmass.identification.batch import _save_one, sanitize_name

    spectra = load_from_files(args.input)
    if args.limit:
        spectra = spectra[:args.limit]
    polarities = ("positive", "negative") if args.polarity == "both" else (args.polarity,)
    resources = load_resources(polarities=polarities,
                               data_dir=_data_dir_from_args(args),
                               model_dir=args.model_dir)
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)
    for i, s in enumerate(spectra, 1):
        annotated = match_spectrum_with_resources(s, resources,
                                                  allow_pubchem=args.online)
        _save_one(annotated, out / f"{sanitize_name(annotated.metadata.get('compound_name', f'Unknown_{i}'))}.csv")
    print(f"matched {len(spectra)} spectra -> {args.output}")
    return 0


def cmd_explain(args) -> int:
    from deepmass.explain.agent import MechanismAgent
    from deepmass.explain.llm import draft_conclusion
    from deepmass.identification.engine import identify_spectrum, load_resources
    from deepmass.io.loaders import load_from_files

    spectra = load_from_files([args.input])
    if args.spectrum_index >= len(spectra):
        print(f"spectrum index {args.spectrum_index} out of range", file=sys.stderr)
        return 2
    query = spectra[args.spectrum_index]
    from deepmass.identification.engine import polarity_of
    pol = polarity_of(query) if args.polarity == "both" else args.polarity
    resources = load_resources(polarities=(pol,), data_dir=_data_dir_from_args(args),
                               model_dir=args.model_dir)
    s = identify_spectrum(query, resources, mechanism=not args.no_mechanism,
                          allow_pubchem=False)
    agent = MechanismAgent()
    if args.evidence_only:
        ev = agent.evidence(s, args.structure_index, args.language)
        payload = {"status": "success", "evidence": ev,
                   "llm_available": agent.llm.available}
    else:
        payload = agent.explain(s, args.structure_index, args.language,
                                regenerate=args.regenerate).as_dict()
    text = payload.get("explanation") or draft_conclusion(payload["evidence"], args.language)
    print(text)
    if args.output:
        Path(args.output).write_text(json.dumps(payload, ensure_ascii=False, indent=2),
                                     encoding="utf-8")
        print(f"\n[saved] {args.output}")
    return 0


def cmd_gui(args) -> int:
    from deepmass.gui.app import main as gui_main
    argv = ["--theme", args.theme, "--lang", args.lang]
    if args.data_version:
        argv.extend(["--data-version", args.data_version])
    if args.no_load:
        argv.append("--no-load")
    return gui_main(argv)


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    if args.command == "identify":
        return cmd_identify(args)
    if args.command in ("specmatching", "match"):
        return cmd_match(args)
    if args.command == "explain":
        return cmd_explain(args)
    if args.command == "gui":
        return cmd_gui(args)
    return 2


if __name__ == "__main__":
    raise SystemExit(main())


