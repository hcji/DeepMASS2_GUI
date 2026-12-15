# -*- coding: utf-8 -*-
"""Split an MGF file into N independent MGF files by spectrum block."""
from __future__ import annotations

import argparse
from pathlib import Path


def read_blocks(path: Path) -> list[list[str]]:
    blocks, current = [], []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines(keepends=True):
        if line.strip().upper() == "BEGIN IONS":
            if current:
                blocks.append(current)
            current = [line]
        elif current:
            current.append(line)
            if line.strip().upper() == "END IONS":
                blocks.append(current)
                current = []
    if current:
        blocks.append(current)
    return blocks


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--parts", type=int, default=4)
    args = ap.parse_args(argv)
    blocks = read_blocks(Path(args.input))
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    parts = [[] for _ in range(args.parts)]
    for i, block in enumerate(blocks):
        parts[i % args.parts].append(block)
    for i, part in enumerate(parts):
        path = out / f"part_{i}.mgf"
        path.write_text("".join("".join(block) for block in part), encoding="utf-8")
        print(f"{path}: {len(part)} spectra")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
