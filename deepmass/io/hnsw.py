# -*- coding: utf-8 -*-
"""HNSW index loader supporting plain and gzip-compressed index files."""
from __future__ import annotations

import gzip
import os
import shutil
import tempfile
from pathlib import Path


def _is_gzip(path: Path) -> bool:
    if path.suffix == ".gz":
        return True
    with open(path, "rb") as fh:
        return fh.read(2) == b"\x1f\x8b"


def load_index(path: str | Path, dim: int = 300, space: str = "l2"):
    """Load an hnswlib index; compressed files are unpacked to a temp file."""
    import hnswlib

    path = Path(path)
    if not _is_gzip(path):
        index = hnswlib.Index(space=space, dim=dim)
        index.load_index(str(path))
        return index

    fd, tmp_name = tempfile.mkstemp(suffix=".bin", prefix="deepmass_index_")
    os.close(fd)
    try:
        with gzip.open(path, "rb") as src, open(tmp_name, "wb") as dst:
            shutil.copyfileobj(src, dst, length=16 * 1024 * 1024)
        index = hnswlib.Index(space=space, dim=dim)
        index.load_index(tmp_name)
        return index
    finally:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
