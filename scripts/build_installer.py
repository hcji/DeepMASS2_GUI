# -*- coding: utf-8 -*-
"""Build the Windows setup installer from ``dist/DeepMASS.exe``.

Requires Inno Setup 6 (``ISCC.exe``) and a prior ``python scripts\\build_exe.py``.
"""
from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ISS = ROOT / "installer" / "DeepMASS.iss"
ISCC_CANDIDATES = [
    Path(r"C:\Users\hchji\AppData\Local\Programs\Inno Setup 6\ISCC.exe"),
    Path(r"C:\Program Files (x86)\Inno Setup 6\ISCC.exe"),
    Path(r"C:\Program Files\Inno Setup 6\ISCC.exe"),
]


def find_iscc() -> str:
    for candidate in ISCC_CANDIDATES:
        if candidate.exists():
            return str(candidate)
    found = shutil.which("ISCC") or shutil.which("iscc")
    if found:
        return found
    env = os.environ.get("INNO_SETUP_ISCC")
    if env and Path(env).exists():
        return env
    raise FileNotFoundError(
        "ISCC.exe not found; install Inno Setup 6 or set INNO_SETUP_ISCC")


def main() -> int:
    if not (ROOT / "dist" / "DeepMASS.exe").exists():
        print("dist/DeepMASS.exe not found; run scripts/build_exe.py first")
        return 1
    args = [find_iscc(), str(ISS)]
    return subprocess.call(args, cwd=str(ROOT))


if __name__ == "__main__":
    raise SystemExit(main())
