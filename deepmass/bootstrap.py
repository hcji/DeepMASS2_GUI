# -*- coding: utf-8 -*-
"""First-run asset downloader for the packaged Windows executable.

The release archives only the application code and dashboard resources.  Data
and model files are downloaded on first launch from the GitHub release (open
source data version) and, for the optional local LLM, from its original host.
"""
from __future__ import annotations

import os
from pathlib import Path

from deepmass.paths import app_dir

RELEASE_TAG = "v2.1.0"
GITHUB_REPO = "hcji/DeepMASS2_GUI"
RELEASE_BASE = f"https://github.com/{GITHUB_REPO}/releases/download/{RELEASE_TAG}"

# (relative destination, exact size in bytes)
RELEASE_ASSETS = [
    ("data/opensource/DeepMassStructureDB-v1.1.csv.gz", 30405918),
    ("data/opensource/references_index_negative_spec2vec.bin.gz", 214302497),
    ("data/opensource/references_index_positive_spec2vec.bin.gz", 576744684),
    ("data/opensource/references_spectrums_negative.pickle.gz", 137081843),
    ("data/opensource/references_spectrums_positive.pickle.gz", 563676962),
    ("model/Ms2Vec_allGNPSnegative.hdf5", 3376736),
    ("model/Ms2Vec_allGNPSnegative.hdf5.syn1neg.npy", 117004928),
    ("model/Ms2Vec_allGNPSnegative.hdf5.wv.vectors.npy", 117004928),
    ("model/Ms2Vec_allGNPSpositive.hdf5", 3396593),
    ("model/Ms2Vec_allGNPSpositive.hdf5.syn1neg.npy", 117685328),
    ("model/Ms2Vec_allGNPSpositive.hdf5.wv.vectors.npy", 117685328),
]

LLM_REL = "model/llm/qwen2.5-1.5b-instruct-q4_k_m.gguf"
LLM_URL = ("https://modelscope.cn/models/Qwen/Qwen2.5-1.5B-Instruct-GGUF/"
           "resolve/master/qwen2.5-1.5b-instruct-q4_k_m.gguf")
LLM_MIN_SIZE = 943 * 1024 * 1024
LLM_EXPECTED_SIZE = 1117320736


def asset_url(name: str) -> str:
    return f"{RELEASE_BASE}/{name}"


def _complete(path: Path, expected_size: int | None = None,
              min_size: int | None = None) -> bool:
    if not path.is_file():
        return False
    size = path.stat().st_size
    if expected_size is not None:
        return size == expected_size
    if min_size is not None:
        return size >= min_size
    return size > 0


def _llm_complete(base: Path) -> bool:
    path = base / LLM_REL
    if not path.is_file():
        return False
    size = path.stat().st_size
    return size >= LLM_MIN_SIZE


def missing_assets(base_dir: str | Path | None = None,
                   include_llm: bool = True) -> list[dict]:
    """Return a list of assets that still need to be downloaded."""
    base = Path(base_dir) if base_dir else app_dir()
    missing = []
    for rel, size in RELEASE_ASSETS:
        if not _complete(base / rel, expected_size=size):
            missing.append({"kind": "release", "path": rel,
                            "url": asset_url(Path(rel).name), "size": size})
    if include_llm and not _llm_complete(base):
        missing.append({"kind": "llm", "path": LLM_REL, "url": LLM_URL,
                        "size": LLM_EXPECTED_SIZE})
    return missing


def _download(url: str, dest: Path, expected_size: int | None = None,
              min_size: int | None = None, label: str | None = None,
              progress=None) -> None:
    import time

    import requests

    dest.parent.mkdir(parents=True, exist_ok=True)
    if _complete(dest, expected_size=expected_size, min_size=min_size):
        if progress:
            progress(label or dest.name, 1, 1)
        return

    part = dest.with_name(dest.name + ".part")
    name = label or dest.name
    last_exc: Exception | None = None
    for attempt in range(5):
        pos = part.stat().st_size if part.is_file() else 0
        if expected_size is not None and pos > expected_size:
            part.unlink()
            pos = 0
        if expected_size is not None and pos == expected_size:
            os.replace(part, dest)
            return
        headers = {"User-Agent": "DeepMASS/2.1"}
        if pos:
            headers["Range"] = f"bytes={pos}-"
        try:
            with requests.get(url, headers=headers, stream=True,
                              timeout=(30, 180), allow_redirects=True) as resp:
                if pos and resp.status_code == 416:
                    if _complete(part, expected_size=expected_size,
                                 min_size=min_size):
                        os.replace(part, dest)
                        return
                    part.unlink(missing_ok=True)
                    continue
                if pos and resp.status_code != 206:
                    # The server ignored Range; restart from the beginning.
                    pos = 0
                    part.unlink(missing_ok=True)
                resp.raise_for_status()
                content_length = int(resp.headers.get("Content-Length") or 0)
                total = (pos + content_length) if content_length else (
                    expected_size or min_size or 0)
                done = pos
                mode = "ab" if pos else "wb"
                if progress:
                    progress(name, done, total)
                with open(part, mode) as fh:
                    for chunk in resp.iter_content(chunk_size=1024 * 1024):
                        if not chunk:
                            continue
                        fh.write(chunk)
                        done += len(chunk)
                        if progress:
                            progress(name, done, total)
            size = part.stat().st_size
            if expected_size is not None and size != expected_size:
                raise RuntimeError(
                    f"download incomplete for {dest.name}: "
                    f"{size} != {expected_size}")
            if min_size is not None and size < min_size:
                raise RuntimeError(
                    f"download incomplete for {dest.name}: {size} < {min_size}")
            os.replace(part, dest)
            if progress:
                progress(name, size, size or 1)
            return
        except Exception as exc:  # network/TLS interruption: resume and retry
            last_exc = exc
            if attempt < 4:
                time.sleep(min(10, 2 * (attempt + 1)))
                continue
            raise
    if last_exc is not None:
        raise last_exc


def ensure_runtime_assets(base_dir: str | Path | None = None,
                          include_llm: bool = True,
                          progress=None) -> list[str]:
    """Download missing runtime assets; return non-fatal LLM warnings."""
    base = Path(base_dir) if base_dir else app_dir()
    warnings: list[str] = []
    for item in missing_assets(base, include_llm=False):
        _download(item["url"], base / item["path"],
                  expected_size=item.get("size"), label=item["path"],
                  progress=progress)
    if include_llm and not _llm_complete(base):
        try:
            _download(LLM_URL, base / LLM_REL,
                      min_size=LLM_MIN_SIZE, label=LLM_REL, progress=progress)
        except Exception as exc:
            warnings.append(f"LLM model download failed: {exc}")
    return warnings
