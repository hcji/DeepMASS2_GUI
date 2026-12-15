# -*- coding: utf-8 -*-
"""Mechanism explanation agent.

The agent is intentionally evidence-first: the local LLM only rewrites a
deterministic fact list and four-section draft.  It never invents peaks or
losses, and the post-filter in :mod:`deepmass.explain.llm` drops sentences that
cite an m/z absent from the evidence.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable

from deepmass.explain import llm as llm_module
from deepmass.explain.evidence import build_evidence, evidence_query_text
from deepmass.explain.kb import MechanismKB, get_kb


@dataclass
class Explanation:
    available: bool
    language: str
    evidence: dict
    docs: list
    explanation: str
    draft: str
    cached: bool = False
    model: str | None = None
    seconds: float | None = None
    message: str | None = None

    def as_dict(self) -> dict:
        return {
            "status": "success",
            "available": self.available,
            "language": self.language,
            "explanation": self.explanation,
            "draft": self.draft,
            "cached": self.cached,
            "model": self.model,
            "seconds": self.seconds,
            "message": self.message,
            "docs": self.docs,
            "evidence": self.evidence,
        }


class MechanismAgent:
    def __init__(self, kb: MechanismKB | None = None, llm=None):
        self.kb = kb or get_kb()
        self.llm = llm or llm_module.get_llm()

    def evidence(self, spectrum, structure_idx: int = 0, language: str = "zh") -> dict:
        return build_evidence(spectrum, structure_idx, language=language)

    def retrieve(self, evidence: dict, top_k: int = 5) -> list:
        return self.kb.retrieve(
            evidence_query_text(evidence),
            loss_masses=[row["mass"] for row in evidence.get("losses", [])],
            frag_mzs=[p["frag_mz"] for p in evidence.get("peaks", [])
                      if p.get("frag_mz") is not None][:8],
            top_k=top_k,
        )

    def explain(self, spectrum, structure_idx: int = 0, language: str = "zh",
                regenerate: bool = False, top_k: int = 5) -> Explanation:
        language = "en" if str(language).lower().startswith("en") else "zh"
        ev = self.evidence(spectrum, structure_idx, language)
        docs = self.retrieve(ev, top_k=top_k)
        draft = llm_module.draft_conclusion(ev, language)
        if not self.llm.available:
            return Explanation(False, language, ev, docs, draft, draft,
                               message=f"Local model not found: {self.llm.path}")
        try:
            result = llm_module.explain(ev, docs, language, regenerate=regenerate)
        except llm_module.LLMUnavailable as exc:
            return Explanation(False, language, ev, docs, draft, draft,
                               message=str(exc))
        return Explanation(True, language, ev, docs,
                           result["text"], result.get("draft") or draft,
                           cached=bool(result.get("cached")),
                           model=result.get("model"),
                           seconds=result.get("seconds"))

    def explain_top(self, spectrum, language: str = "zh",
                    regenerate: bool = False) -> Explanation:
        return self.explain(spectrum, 0, language, regenerate=regenerate)


def explain_candidate(spectrum, structure_idx: int = 0, language: str = "zh",
                      regenerate: bool = False, top_k: int = 5) -> dict:
    return MechanismAgent().explain(spectrum, structure_idx, language,
                                    regenerate=regenerate, top_k=top_k).as_dict()


def list_kb_docs(kb: MechanismKB | None = None) -> int:
    kb = kb or get_kb()
    kb._load()
    return len(kb._docs or [])
