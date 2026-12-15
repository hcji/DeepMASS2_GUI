# -*- coding: utf-8 -*-
"""Path resolution for the refactored DeepMASS project.

The layout is deliberately simple: all runtime assets live next to the project
root (``data/``, ``model/``, ``examples/``); each location can be overridden by
an environment variable so a shared read-only data directory can be used.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]


def app_dir() -> Path:
    """Project root (or the directory containing the frozen executable)."""
    env = os.environ.get("DEEPMASS_HOME")
    if env:
        return Path(env).resolve()
    if getattr(sys, "frozen", False):
        exe_dir = Path(sys.executable).resolve().parent
        # Prefer a directory that already contains runtime data/model assets.
        for candidate in (exe_dir, exe_dir.parent):
            if (candidate / "data").is_dir() or (candidate / "model").is_dir():
                return candidate
        return exe_dir
    return PROJECT_ROOT.resolve()


DATA_VERSIONS = ("nist", "opensource")


def data_version_dir(version: str = "nist") -> Path:
    """Directory for one reference-library release (``nist`` or ``opensource``)."""
    key = str(version).strip().lower()
    if key not in DATA_VERSIONS:
        raise ValueError(f"unknown data version {version!r}; use one of {DATA_VERSIONS}")
    return (app_dir() / "data" / key).resolve()


def data_dir_for(version: str = "nist") -> Path:
    """Resolve a data version, falling back to open source if NIST is absent."""
    key = str(version).strip().lower()
    if key not in DATA_VERSIONS:
        key = "nist"
    target = data_version_dir(key)
    if key == "nist" and not (target / DB_NAME).exists():
        alt = data_version_dir("opensource")
        if (alt / DB_NAME).exists():
            return alt
    return target


def data_dir() -> Path:
    env = os.environ.get("DEEPMASS_DATA_DIR")
    if env:
        return Path(env).resolve()
    version = os.environ.get("DEEPMASS_DATA_VERSION", "nist").strip().lower()
    if version not in DATA_VERSIONS:
        version = "nist"
    return data_dir_for(version)


def model_dir() -> Path:
    return Path(os.environ.get("DEEPMASS_MODEL_DIR", app_dir() / "model")).resolve()


def examples_dir() -> Path:
    env = os.environ.get("DEEPMASS_EXAMPLE_DIR")
    if env:
        return Path(env).resolve()
    meipass = getattr(sys, "_MEIPASS", None)
    if getattr(sys, "frozen", False) and meipass:
        bundled = Path(meipass) / "examples"
        if bundled.is_dir():
            return bundled.resolve()
    return (app_dir() / "examples").resolve()


# ------------------------------------------------------------------ asset names
DB_NAME = "DeepMassStructureDB-v1.1.csv.gz"
REFERENCE_NAMES = {
    "positive": "references_spectrums_positive.pickle.gz",
    "negative": "references_spectrums_negative.pickle.gz",
}
INDEX_NAMES = {
    "positive": "references_index_positive_spec2vec.bin.gz",
    "negative": "references_index_negative_spec2vec.bin.gz",
}
MODEL_NAMES = {
    "positive": "Ms2Vec_allGNPSpositive.hdf5",
    "negative": "Ms2Vec_allGNPSnegative.hdf5",
}

MECHANISM_KB_DIR = "mechanism_kb"
