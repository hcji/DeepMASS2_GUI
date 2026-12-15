# -*- coding: utf-8 -*-
"""Transparent pickle reader for plain and gzip-compressed assets."""
from __future__ import annotations

import gzip
import pickle
from pathlib import Path


def open_pickle(path: str | Path):
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "rb")
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rb")
    return open(path, "rb")


def load_pickle(path: str | Path):
    with open_pickle(path) as fh:
        return pickle.load(fh)
