# -*- coding: utf-8 -*-
"""Local GGUF chat model used by the mechanism explanation panel.

The model is bundled with the application (``model/llm/*.gguf``) and runs on the
CPU through llama.cpp; nothing is sent to a remote service.  Generation is
constrained: the prompt contains a fact list and a deterministically computed
draft, and the answer is post-filtered against the evidence m/z values.  Results
are cached on disk so repeated clicks are instant.
"""
from __future__ import annotations

import atexit
import hashlib
import json
import os
import re
import threading
import time
from pathlib import Path

from deepmass.paths import app_dir

DEFAULT_MODEL = "qwen2.5-1.5b-instruct-q4_k_m.gguf"
MAX_TOKENS = 480
PROMPT_VERSION = "fact-list-v5"


class LLMUnavailable(RuntimeError):
    pass


def _model_path() -> Path:
    env = os.environ.get("DEEPMASS_LLM_MODEL")
    if env:
        return Path(env)
    folder = app_dir() / "model" / "llm"
    preferred = folder / DEFAULT_MODEL
    if preferred.exists():
        return preferred
    if folder.exists():
        candidates = sorted(folder.glob("*.gguf"), key=lambda p: -p.stat().st_size)
        if candidates:
            return candidates[0]
    return preferred


def _cache_dir() -> Path:
    env = os.environ.get("DEEPMASS_LLM_CACHE")
    base = Path(env) if env else app_dir() / "data" / "mechanism_kb" / "cache"
    base.mkdir(parents=True, exist_ok=True)
    return base


class LocalLLM:
    def __init__(self):
        self.path = _model_path()
        self._llm = None
        self._lock = threading.RLock()
        self.last_error = ""

    @property
    def available(self) -> bool:
        return self.path.exists()

    def _load(self):
        with self._lock:
            if self._llm is not None:
                return self._llm
            if not self.path.exists():
                raise LLMUnavailable(f"Local model not found: {self.path}")
            try:
                from llama_cpp import Llama
            except Exception as exc:  # pragma: no cover - optional dependency
                raise LLMUnavailable(
                    "llama-cpp-python is not installed; install it with "
                    "`pip install llama-cpp-python`."
                ) from exc
            threads = max(2, min(8, (os.cpu_count() or 4) - 2))
            try:
                self._llm = Llama(model_path=str(self.path), n_ctx=4096,
                                  n_threads=threads, verbose=False)
            except Exception as exc:
                raise LLMUnavailable(f"Could not load the local model: {exc}") from exc
            return self._llm

    def chat(self, messages: list[dict], max_tokens: int = MAX_TOKENS,
             temperature: float = 0.2) -> dict:
        llm = self._load()
        t0 = time.time()
        out = llm.create_chat_completion(messages=messages, max_tokens=max_tokens,
                                         temperature=temperature)
        text = _clean_output(out["choices"][0]["message"]["content"] or "")
        return {"text": text, "seconds": round(time.time() - t0, 2),
                "model": self.path.name, "usage": out.get("usage", {})}


_LLM: LocalLLM | None = None


def get_llm() -> LocalLLM:
    global _LLM
    if _LLM is None:
        _LLM = LocalLLM()
    return _LLM


def close_llm() -> None:
    """Free the GGUF model before interpreter teardown.

    llama-cpp's ``Llama.__del__`` runs after ctypes globals may already be
    cleared at shutdown, which otherwise prints a harmless TypeError traceback.
    """
    global _LLM
    llm = _LLM
    _LLM = None
    if llm is None:
        return
    model = getattr(llm, "_llm", None)
    if model is not None:
        try:
            model.close()
        except Exception:
            pass
        llm._llm = None


atexit.register(close_llm)


def _clean_output(text: str) -> str:
    """Strip Markdown decorations the model may still emit."""
    text = re.sub(r"^\s*#{1,6}\s*", "", text, flags=re.M)
    text = text.replace("**", "").replace("`", "")
    text = re.sub(r"^\s*[-•*]\s+", "", text, flags=re.M)
    text = re.sub(r"\n{3,}", "\n\n", text)
    text = text.strip()
    if len(text) > 1000:
        cut = text.rfind("。", 0, 1000)
        text = text[:cut + 1] if cut > 200 else text[:1000]
    return text


# --------------------------------------------------------------------- prompt
SYSTEM_ZH = (
    "你是质谱机理解释的改写助手。你会收到一份“事实清单”和一段“结论草案”。\n"
    "任务：把事实清单和结论草案改写成四段通顺的中文解释，依次以“总体判断：”“关键碎片与丢失：”"
    "“与参考谱一致性：”“局限与替代解释：”开头。\n"
    "硬性要求：只能使用清单中的数字与结论；不得新增或推测峰、m/z、中性丢失、官能团、"
    "邻居或文献；清单中没有的内容一律不写；标记为“不支持”的必须如实说明；"
    "不要逐峰分析（最多引用 3 个峰）；全文不超过 250 字；不要使用 #、*、- 等符号或列表。"
)
SYSTEM_EN = (
    "You rewrite mechanism explanations. You receive a FACT LIST and a DRAFT conclusion. "
    "Rewrite them into four plain English paragraphs starting with 'Overall: ', "
    "'Fragments and losses: ', 'Reference agreement: ', 'Limitations: '. "
    "Use only the numbers and conclusions in the fact list; never add peaks, m/z values, "
    "losses, functional groups, neighbours or references; state 'not supported' when the "
    "fact list does. Cite at most three peaks. At most 170 words, no Markdown symbols."
)


def _num(value, digits: int = 3) -> str:
    try:
        return f"{float(value):.{digits}f}"
    except Exception:
        return "N/A"


def draft_sections(ev: dict, language: str = "zh") -> list[tuple[str, str]]:
    """Deterministic four-section conclusion computed from the evidence."""
    zh = language != "en"
    f, t = ev["fragments"], ev["terms"]
    n, m = f.get("n_query_peaks", 0), f.get("n_query_matched", 0)
    frag_score = t.get("fragmine_score")
    obs_frac = t.get("observed_fraction")
    sup_losses = [r["label"] for r in ev["losses"] if r.get("supported")]
    bad_losses = [r["label"] for r in ev["losses"] if not r.get("supported")]
    shared = set()
    for nb in ev["neighbors"]:
        shared.update(nb["shared_losses"])
    term_sup = float(t.get("scaffold_support") or 0.0)
    term_pen = float(t.get("scaffold_penalty") or 0.0)
    ref_agree = float(t.get("ref_agreement") or 0.0)
    mult = (ev["candidate"].get("scores") or {}).get("multiplier")
    if zh:
        s1 = (f"候选解释了 {m}/{n} 个观测峰（观测覆盖 {_num(obs_frac, 3)}），"
              f"Fragmine 综合分 {_num(frag_score, 3)}；识别到 {len(ev['losses'])} 个"
              f"常见中性丢失，其中 {len(sup_losses)} 个同时具备结构单元并预测出产物离子。")
        if ev["losses"]:
            parts = []
            if sup_losses:
                parts.append("机制支持：" + "、".join(sup_losses))
            if bad_losses:
                parts.append("未同时满足：" + "、".join(bad_losses))
            s2 = "；".join(parts) + "。"
        else:
            s2 = "未识别到常见中性丢失，无法据此判断丢失机制。"
        if shared:
            verdict = ("参考共享模式与骨架对该候选有一定支持" if term_sup >= 0.05
                       else "参考共享模式与骨架对该候选支持有限")
            s3 = (f"前 {len(ev['neighbors'])} 个近邻共享 {len(shared)} 类丢失"
                  f"（{'、'.join(sorted(shared))}），参考一致性 {_num(ref_agree, 2)}，"
                  f"骨架支持 {_num(term_sup, 2)}、骨架惩罚 {_num(term_pen, 2)}，{verdict}。")
        else:
            s3 = (f"前 {len(ev['neighbors'])} 个近邻没有共享任何丢失类别，"
                  f"参考谱证据不足以支持或否定该解释。")
        s4 = (f"{n - m} 个观测峰未被解释"
              + (f"；{len(bad_losses)} 个观测丢失未同时满足结构单元与产物离子预测" if bad_losses else "")
              + f"；机制乘子 {_num(mult, 3)}，不能替代谱图与结构相似度证据。")
        return [("总体判断", s1), ("关键碎片与丢失", s2),
                ("与参考谱一致性", s3), ("局限与替代解释", s4)]

    s1 = (f"The candidate explains {m}/{n} observed peaks (observed coverage "
          f"{_num(obs_frac, 3)}), Fragmine score {_num(frag_score, 3)}; "
          f"{len(ev['losses'])} common neutral losses were recognised and "
          f"{len(sup_losses)} of them have both the structural unit and a predicted product ion.")
    if ev["losses"]:
        parts = []
        if sup_losses:
            parts.append("mechanism-supported: " + ", ".join(sup_losses))
        if bad_losses:
            parts.append("not fully supported: " + ", ".join(bad_losses))
        s2 = "; ".join(parts) + "."
    else:
        s2 = "No common neutral loss was recognised, so loss mechanism cannot be judged."
    if shared:
        verdict = ("reference-shared loss patterns and scaffold partly support this candidate"
                   if term_sup >= 0.05
                   else "reference-shared loss patterns and scaffold support is limited")
        s3 = (f"The nearest {len(ev['neighbors'])} neighbours share {len(shared)} loss "
              f"classes ({', '.join(sorted(shared))}), reference agreement "
              f"{_num(ref_agree, 2)}, scaffold support {_num(term_sup, 2)} and penalty "
              f"{_num(term_pen, 2)}; {verdict}.")
    else:
        s3 = (f"None of the nearest {len(ev['neighbors'])} neighbours shares a loss class, "
              f"so reference evidence neither supports nor contradicts the explanation.")
    s4 = (f"{n - m} observed peaks remain unexplained"
          + (f"; {len(bad_losses)} observed losses lack both structural-unit and product-ion support"
             if bad_losses else "")
          + f"; the mechanism multiplier {_num(mult, 3)} is not a substitute "
            f"for spectral and structural evidence.")
    return [("Overall", s1), ("Fragments and losses", s2),
            ("Reference agreement", s3), ("Limitations", s4)]


def draft_conclusion(ev: dict, language: str = "zh") -> str:
    sep = "：" if language != "en" else ": "
    return "\n".join(label + sep + text for label, text in draft_sections(ev, language))


def _fmt_peak(p: dict, zh: bool = True) -> str:
    if zh:
        bits = [f"观测 m/z {p['mz']:.4f}", f"相对强度 {p['intensity']:.3f}"]
    else:
        bits = [f"observed m/z {p['mz']:.4f}", f"rel.int {p['intensity']:.3f}"]
    if p.get("frag_mz") is not None:
        comp = p.get("frag_composition") or "?"
        origin = p.get("frag_origin") or ""
        if zh:
            bits.append(f"由候选碎片 m/z {p['frag_mz']:.4f}（组成 {comp}"
                        + (f"，{origin}" if origin else "") + "）解释")
        else:
            bits.append(f"explained by candidate fragment m/z {p['frag_mz']:.4f} "
                        f"(composition {comp}" + (f", {origin}" if origin else "") + ")")
    if p.get("loss_label"):
        bits.append(("对应丢失 " if zh else "loss ") + p["loss_label"])
    return "；".join(bits) if zh else "; ".join(bits)


def _fact_list(ev: dict, docs: list[dict], language: str) -> str:
    zh = language != "en"
    q, c, t = ev["query"], ev["candidate"], ev["terms"]
    f = ev["fragments"]
    lines = []
    matched = [p for p in ev["peaks"] if p.get("matched")]
    shared_all = sorted({x for nb in ev["neighbors"] for x in nb["shared_losses"]})
    if zh:
        lines.append("事实清单（只可使用以下事实）：")
        lines.append(f"1. 查询：{q.get('polarity')} 离子，前体离子 m/z {q.get('precursor_mz')}"
                     f"（离子质量），{q.get('n_peaks')} 个观测峰。")
        lines.append(f"2. 候选：{c.get('title') or '(无名称)'}，分子式 {c.get('formula')}；"
                     f"Fragmine 综合分 {t.get('fragmine_score')}（观测覆盖 "
                     f"{t.get('observed_fraction')}，{f.get('n_predicted')} 个 top-150 碎片中 "
                     f"{f.get('n_matched')} 个被观测到）；丢失覆盖 {t.get('loss_coverage')}；"
                     f"参考一致性 {t.get('ref_agreement')}；骨架支持 "
                     f"{t.get('scaffold_support')}；骨架惩罚 {t.get('scaffold_penalty')}；"
                     f"机制乘子 {t.get('multiplier')}。")
        if matched:
            lines.append("3. 匹配峰示例（最多 3 个，事实）：")
            for p in matched[:3]:
                lines.append("   - " + _fmt_peak(p, True))
        else:
            lines.append("3. 没有观测峰被候选碎片解释。")
        if ev["losses"]:
            lines.append("4. 识别到的中性丢失（事实）：")
            for r in ev["losses"][:6]:
                grp = ("、".join(r["groups"]) + "（有结构单元）") if r["groups"] else "无"
                pred = "是" if r.get("predicted") else "否"
                sup = "支持" if r.get("supported") else "不支持"
                lines.append(f"   - {r['label']}（{r['mass']} Da）：{r['n_peaks']} 个峰；"
                             f"候选官能团：{grp}；预测产物离子：{pred}；机制判定：{sup}；"
                             f"{r['neighbors_total']} 个参考邻居中 {r['neighbors_with']} 个也出现。")
        else:
            lines.append("4. 未识别到常见中性丢失。")
        lines.append(f"5. 邻居汇总：前 {len(ev['neighbors'])} 个近邻共享的丢失类别："
                     + ("、".join(shared_all) if shared_all else "无") + "。")
        if ev["neighbors"]:
            lines.append("6. 最近邻示例（事实）：")
            for n in ev["neighbors"][:3]:
                shared = "、".join(n["shared_losses"]) if n["shared_losses"] else "无"
                lines.append(f"   - {n['name'][:40]}；sim {n['sim']}；骨架 "
                             f"{n.get('scaffold_sim')}；共享峰 {n['shared_peaks']}；"
                             f"共享丢失 {shared}；一致性 {n.get('agreement')}；"
                             f"支持 {n['support']}；惩罚 {n['penalty']}。")
        if docs:
            lines.append("7. 检索到的机制背景（只是规则，不是本谱图的观测，不得当作证据）：")
            for d in docs[:3]:
                meta = d.get("meta") or {}
                tag = meta.get("category") or meta.get("kind") or ""
                lines.append(f"   - [{tag}] {d['text'][:220]}")
    else:
        lines.append("FACT LIST (use only these facts):")
        lines.append(f"1. Query: {q.get('polarity')} ion, precursor m/z {q.get('precursor_mz')} "
                     f"(ion mass), {q.get('n_peaks')} observed peaks.")
        lines.append(f"2. Candidate: {c.get('title') or '(unnamed)'}, formula {c.get('formula')}; "
                     f"Fragmine score {t.get('fragmine_score')} (observed fraction "
                     f"{t.get('observed_fraction')}, {f.get('n_matched')} of "
                     f"{f.get('n_predicted')} top-150 fragments observed); loss coverage "
                     f"{t.get('loss_coverage')}; reference agreement {t.get('ref_agreement')}; "
                     f"scaffold support {t.get('scaffold_support')}; scaffold penalty "
                     f"{t.get('scaffold_penalty')}; mechanism multiplier {t.get('multiplier')}.")
        if matched:
            lines.append("3. Example matched peaks (max 3, facts):")
            for p in matched[:3]:
                lines.append("   - " + _fmt_peak(p, False))
        else:
            lines.append("3. No observed peak is explained by the candidate fragments.")
        if ev["losses"]:
            lines.append("4. Recognised neutral losses (facts):")
            for r in ev["losses"][:6]:
                grp = ", ".join(r["groups"]) if r["groups"] else "none"
                pred = "yes" if r.get("predicted") else "no"
                sup = "supported" if r.get("supported") else "not supported"
                lines.append(f"   - {r['label']} ({r['mass']} Da): {r['n_peaks']} peaks; "
                             f"candidate groups: {grp}; predicted product ion: {pred}; "
                             f"mechanism: {sup}; seen in {r['neighbors_with']}/"
                             f"{r['neighbors_total']} neighbours.")
        else:
            lines.append("4. No common neutral loss recognised.")
        lines.append(f"5. Neighbour summary: shared loss classes among the nearest "
                     f"{len(ev['neighbors'])} neighbours: "
                     + (", ".join(shared_all) if shared_all else "none") + ".")
        if ev["neighbors"]:
            lines.append("6. Nearest-neighbour examples (facts):")
            for n in ev["neighbors"][:3]:
                shared = ", ".join(n["shared_losses"]) if n["shared_losses"] else "none"
                lines.append(f"   - {n['name'][:40]}; sim {n['sim']}; scaffold "
                             f"{n.get('scaffold_sim')}; shared peaks {n['shared_peaks']}; "
                             f"shared losses {shared}; agreement {n.get('agreement')}; "
                             f"support {n['support']}; penalty {n['penalty']}.")
        if docs:
            lines.append("7. Retrieved mechanism background (rules only, not observations):")
            for d in docs[:3]:
                meta = d.get("meta") or {}
                tag = meta.get("category") or meta.get("kind") or ""
                lines.append(f"   - [{tag}] {d['text'][:220]}")
    return "\n".join(lines)


def build_messages(ev: dict, docs: list[dict], language: str = "zh") -> list[dict]:
    zh = language != "en"
    facts = _fact_list(ev, docs, language)
    draft = draft_conclusion(ev, language)
    if zh:
        user = (facts + "\n\n结论草案（逐段改写，每段结论必须与草案一致）：\n" + draft +
                "\n\n要求：只改写措辞，不改变任何数字和结论；不得新增评价性说法"
                "（如“一致性好”“可信”），除非草案已写；四段，总字数不超过 250。")
    else:
        user = (facts + "\n\nDRAFT (rewrite paragraph by paragraph, keep every conclusion):\n"
                + draft + "\n\nOnly rephrase; change no number or conclusion; add no evaluative "
                "claims (e.g. 'good agreement') unless the draft has one; four paragraphs, "
                "at most 170 words.")
    return [
        {"role": "system", "content": SYSTEM_ZH if zh else SYSTEM_EN},
        {"role": "user", "content": user},
    ]


SECTION_LABELS = (
    "总体判断：", "关键碎片与丢失：", "与参考谱一致性：", "局限与替代解释：",
    "Overall:", "Fragments and losses:", "Reference agreement:", "Limitations:",
)


def _sectionize(text: str) -> str:
    for label in SECTION_LABELS:
        text = re.sub(r"(?<!^)\s*" + re.escape(label), "\n" + label, text, flags=re.M)
    return text.strip()


def validate_text(text: str, allowed_mz: list[float]) -> str:
    """Drop sentences that cite an m/z value absent from the evidence."""
    if not text:
        return text
    text = _sectionize(text)
    allowed = [float(x) for x in allowed_mz or []]

    def ok_sentence(sentence: str) -> bool:
        for num in re.findall(r"\d+\.\d{2,5}", sentence):
            v = float(num)
            if v < 20.0:
                # scores, ratios and multipliers are not m/z values
                continue
            if not any(abs(v - a) <= 0.01 for a in allowed):
                return False
        return True

    sentences = re.split(r"(?<=[。！？])\s*|(?<=[.!?])(?=\s|$)", text)
    kept = [s.strip() for s in sentences if s.strip() and ok_sentence(s)]
    out = ""
    for sentence in kept:
        if out:
            if sentence.startswith(SECTION_LABELS):
                out += "\n"
            elif not re.search(r"[\u4e00-\u9fff]", sentence) and not out.endswith("\n"):
                out += " "
        out += sentence
    return _sectionize(out)


# ---------------------------------------------------------------------- cache
def cache_key(ev: dict, docs: list[dict], language: str, model: str) -> str:
    payload = {
        "candidate": ev["candidate"].get("inchikey") or ev["candidate"].get("smiles"),
        "query": ev["query"],
        "terms": ev["terms"],
        "fragments": ev["fragments"],
        "peaks": [(p["mz"], p["intensity"], p.get("matched"), p.get("loss_label")) for p in ev["peaks"]],
        "losses": [(r["label"], r["n_peaks"], r["has_group"], r["neighbors_with"]) for r in ev["losses"]],
        "docs": [d.get("id") for d in docs],
        "lang": language,
        "model": model,
        "prompt": PROMPT_VERSION,
    }
    return hashlib.sha1(json.dumps(payload, sort_keys=True, default=str).encode("utf-8")).hexdigest()


def cached_explanation(key: str) -> dict | None:
    path = _cache_dir() / f"{key}.json"
    if path.exists():
        try:
            return json.loads(path.read_text(encoding="utf-8"))
        except Exception:
            return None
    return None


def store_explanation(key: str, payload: dict) -> None:
    try:
        (_cache_dir() / f"{key}.json").write_text(
            json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    except Exception:
        pass


def explain(ev: dict, docs: list[dict], language: str = "zh",
            regenerate: bool = False) -> dict:
    """Generate (or load) the mechanism narrative for one candidate."""
    llm = get_llm()
    if not llm.available:
        raise LLMUnavailable(f"Local model not found: {llm.path}")
    key = cache_key(ev, docs, language, llm.path.name)
    if not regenerate:
        cached = cached_explanation(key)
        if cached:
            cached["cached"] = True
            return cached
    messages = build_messages(ev, docs, language)
    result = llm.chat(messages)
    text = validate_text(result["text"], ev.get("allowed_mz") or [])
    if len(text) < 40:
        text = draft_conclusion(ev, language)
    payload = {
        "text": text,
        "draft": draft_conclusion(ev, language),
        "docs": docs,
        "model": result.get("model"),
        "seconds": result.get("seconds"),
        "usage": result.get("usage"),
        "cached": False,
        "language": language,
    }
    store_explanation(key, payload)
    return payload
