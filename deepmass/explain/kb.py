# -*- coding: utf-8 -*-
"""Mechanism knowledge base: MSMine fragmentation skill documents.

Documents are shipped as ``data/mechanism_kb/docs.jsonl``; the TF-IDF index is
built lazily on first use so the file stays portable across numpy/sklearn builds.
"""
from __future__ import annotations

import json
import os
import sys
import threading
from pathlib import Path
from typing import Iterable

import numpy as np

from deepmass.paths import app_dir


def _kb_dir() -> Path:
    env = os.environ.get("DEEPMASS_KB_DIR")
    if env:
        return Path(env)
    meipass = getattr(sys, "_MEIPASS", None)
    if getattr(sys, "frozen", False) and meipass:
        bundled = Path(meipass) / "data" / "mechanism_kb"
        if bundled.is_dir():
            return bundled
    return app_dir() / "data" / "mechanism_kb"


class MechanismKB:
    def __init__(self, kb_dir: Path | None = None):
        self.dir = Path(kb_dir) if kb_dir else _kb_dir()
        self._docs: list[dict] | None = None
        self._vectorizer = None
        self._matrix = None
        self._lock = threading.RLock()

    # ------------------------------------------------------------------ load
    @property
    def available(self) -> bool:
        return (self.dir / "docs.jsonl").exists()

    def _load(self):
        with self._lock:
            if self._docs is not None:
                return
            path = self.dir / "docs.jsonl"
            docs = []
            if path.exists():
                with open(path, encoding="utf-8") as fh:
                    for line in fh:
                        line = line.strip()
                        if not line:
                            continue
                        try:
                            docs.append(json.loads(line))
                        except Exception:
                            continue
            self._docs = docs

    def _build(self):
        self._load()
        with self._lock:
            if self._matrix is not None:
                return
            if not self._docs:
                self._matrix = np.zeros((0, 0))
                return
            from sklearn.feature_extraction.text import TfidfVectorizer

            texts = [d["text"] for d in self._docs]
            vec = TfidfVectorizer(stop_words="english", ngram_range=(1, 2),
                                  min_df=2, sublinear_tf=True, max_features=200000)
            matrix = vec.fit_transform(texts)
            # normalise rows so cosine = dot product
            from sklearn.preprocessing import normalize
            self._matrix = normalize(matrix)
            self._vectorizer = vec

    # -------------------------------------------------------------- retrieve
    def retrieve(self, query_text: str, loss_masses: Iterable[float] = (),
                 frag_mzs: Iterable[float] = (), top_k: int = 6) -> list[dict]:
        if not self.available:
            return []
        self._build()
        if not self._docs:
            return []
        from sklearn.preprocessing import normalize

        q = normalize(self._vectorizer.transform([query_text or ""]))
        cos = np.asarray((self._matrix @ q.T).todense()).ravel()
        loss_masses = [float(x) for x in loss_masses if x is not None]
        frag_mzs = [float(x) for x in frag_mzs if x is not None]
        q_lower = (query_text or "").lower()

        scored = []
        for i, doc in enumerate(self._docs):
            meta = doc.get("meta") or {}
            struct = 0.0
            lm = meta.get("loss_mass")
            if lm is not None and loss_masses:
                if min(abs(float(lm) - m) for m in loss_masses) <= 0.05:
                    struct = 1.0
            fm = meta.get("frag_mz")
            if fm is not None and frag_mzs and struct < 0.8 and float(fm) >= 100.0:
                # low-mass ions (m/z 59, 71, ...) are too unspecific to retrieve on
                if min(abs(float(fm) - m) for m in frag_mzs) <= 0.02:
                    struct = 0.8
            feat = (meta.get("feature") or "").strip().lower()
            if feat and len(feat) >= 4 and feat in q_lower and struct < 0.5:
                struct = 0.5
            score = 0.55 * float(cos[i]) + 0.45 * struct
            if struct == 0.0 and cos[i] < 0.03:
                continue
            scored.append((score, float(cos[i]), struct, i))

        scored.sort(key=lambda x: -x[0])
        out, seen = [], set()
        for score, c, s, i in scored:
            doc = self._docs[i]
            key = doc["text"][:90]
            if key in seen:
                continue
            seen.add(key)
            out.append({
                "id": doc.get("id"),
                "text": doc["text"],
                "meta": doc.get("meta") or {},
                "score": round(score, 4),
                "cosine": round(c, 4),
                "structural": round(s, 2),
            })
            if len(out) >= top_k:
                break
        return out


_KB: MechanismKB | None = None


def get_kb() -> MechanismKB:
    global _KB
    if _KB is None:
        _KB = MechanismKB()
    return _KB
