# -*- coding: utf-8 -*-
"""Fetch the optional local GGUF model for the mechanism explanation agent.

    python scripts/fetch_llm_model.py

Without the model the agent still returns the deterministic four-section draft
and reports ``available=false``.  Download is resumable; only needed once.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

URL = ("https://modelscope.cn/models/Qwen/Qwen2.5-1.5B-Instruct-GGUF/resolve/master/"
       "qwen2.5-1.5b-instruct-q4_k_m.gguf")
FILENAME = "qwen2.5-1.5b-instruct-q4_k_m.gguf"
EXPECTED = 943 * 1024 * 1024
ROOT = Path(__file__).resolve().parents[1]


def human(n: float) -> str:
    for unit in ("B", "KB", "MB", "GB"):
        if n < 1024 or unit == "GB":
            return f"{n:.1f} {unit}"
        n /= 1024
    return f"{n:.1f} GB"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--url", default=URL)
    ap.add_argument("--out", default=str(ROOT / "model" / "llm" / FILENAME))
    args = ap.parse_args(argv)

    import requests

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    if out.exists() and out.stat().st_size >= EXPECTED:
        print(f"already present: {out} ({human(out.stat().st_size)})")
        return 0

    pos = out.stat().st_size if out.exists() else 0
    headers = {"Range": f"bytes={pos}-"} if pos else {}
    with requests.get(args.url, headers=headers, stream=True, timeout=60) as resp:
        if resp.status_code not in (200, 206):
            print(f"download failed: HTTP {resp.status_code}", file=sys.stderr)
            return 1
        mode = "ab" if resp.status_code == 206 and pos else "wb"
        total = pos + int(resp.headers.get("Content-Length") or 0)
        done = pos
        with open(out, mode) as fh:
            for chunk in resp.iter_content(chunk_size=1024 * 1024):
                if not chunk:
                    continue
                fh.write(chunk)
                done += len(chunk)
                if total:
                    print(f"\r{human(done)} / {human(total)} "
                          f"({100.0 * done / total:5.1f}%)", end="", flush=True)
    print()
    size = out.stat().st_size
    if size < EXPECTED:
        print(f"warning: {size} bytes is smaller than expected", file=sys.stderr)
        return 1
    print(f"saved {out} ({human(size)})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
