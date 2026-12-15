# -*- coding: utf-8 -*-
"""Build the standalone Windows GUI executable (``dist/DeepMASS.exe``).

Usage:
    python scripts\build_exe.py
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def main() -> int:
    cmd = [
        sys.executable, "-m", "PyInstaller",
        "--noconfirm", "--clean",
        "--onefile", "--windowed",
        "--name", "DeepMASS",
        "--add-data", "deepmass/gui/resources;deepmass/gui/resources",
        "--add-data", "examples/all_casmi/all_casmi.mgf;examples/all_casmi",
        "--add-data", "data/mechanism_kb;data/mechanism_kb",
        "--collect-submodules", "deepmass",
        "--collect-data", "matchms",
        "--collect-data", "rdkit",
        "--collect-data", "ms_entropy",
        "--collect-data", "molmass",
        "--collect-data", "certifi",
        "--hidden-import", "molmass",
        "--exclude-module", "pytest",
        "--exclude-module", "tkinter",
        "DeepMASS.py",
    ]
    return subprocess.call(cmd, cwd=str(ROOT))


if __name__ == "__main__":
    raise SystemExit(main())
