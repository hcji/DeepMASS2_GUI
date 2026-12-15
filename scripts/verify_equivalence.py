#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Run the equivalence and schema checks in one command."""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

if __name__ == "__main__":
    cmd = [sys.executable, "-m", "pytest", "-q", str(ROOT / "tests")]
    raise SystemExit(subprocess.call(cmd, cwd=ROOT))
