# -*- coding: utf-8 -*-
"""Extract candidate-conditioned mechanism evidence for the explanation panel.

The panel must explain *why* a clicked candidate does or does not fit the query
spectrum, so the payload lists the matched peaks, the recognised neutral losses
(with functional-group support), and how the retrieved reference neighbours agree
with the candidate.  It reuses exactly the scoring code from
:mod:`core.annotating.mechanism`, so the narrative and the ranking never disagree.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger

from deepmass.identification import mechanism

RDLogger.DisableLog("rdApp.*")

FG_LABELS_ZH = {
    "hydroxyl": "羟基", "phenol": "酚羟基", "carboxyl": "羧基", "ester": "酯",
    "amide": "酰胺", "amine": "胺", "ether": "醚", "ketone": "酮",
    "aldehyde": "醛", "aromatic_ring": "芳环", "sugar_ring": "糖环",
    "sulfate": "硫酸酯", "phosphate": "磷酸酯", "lactone": "内酯",
    "n_heterocycle": "含氮杂环", "peptide_bond": "肽键", "glycosidic_link": "糖苷键",
    "formyl": "甲酰基", "sulfonate": "磺酸基",
}


def _fg_label(name: str, language: str) -> str:
    if str(language).lower().startswith("en"):
        return name
    return FG_LABELS_ZH.get(name, name)


def _f(value):
    try:
        if value is None or (isinstance(value, float) and np.isnan(value)):
            return None
        return float(value)
    except Exception:
        return None


def _s(value):
    if value is None:
        return ""
    try:
        if isinstance(value, float) and np.isnan(value):
            return ""
    except Exception:
        pass
    return str(value)


def _loss_groups(mol, cls: int) -> list[str]:
    if mol is None or cls < 0:
        return []
    return [g for g in mechanism.LOSS_RULES[cls][1]
            if mechanism.PATTERNS.get(g) is not None and mol.HasSubstructMatch(mechanism.PATTERNS[g])]


def _polarity(s) -> str:
    value = (s.metadata or {}).get("ionmode", "positive") or "positive"
    return "negative" if "neg" in str(value).lower() else "positive"


def _composition(frag: dict) -> str:
    """Hill-order composition of the predicted fragment (capped, neutral)."""
    counts = [("C", frag.get("n_C", 0)), ("H", frag.get("n_H", 0)),
              ("N", frag.get("n_N", 0)), ("O", frag.get("n_O", 0)),
              ("S", frag.get("n_S", 0)), ("P", frag.get("n_P", 0))]
    text = "".join(f"{el}{int(n) if n != 1 else ''}" for el, n in counts if n)
    return text or "?"


def build_evidence(spectrum, structure_idx: int, language: str = "zh") -> dict:
    from deepmass.fragmentation import generator as fragmentation

    md = spectrum.metadata or {}
    annotation: pd.DataFrame | None = md.get("annotation")
    if annotation is None or annotation.empty:
        raise ValueError("This spectrum has no identification result.")
    ann = annotation.reset_index(drop=True)
    if structure_idx < 0 or structure_idx >= len(ann):
        raise ValueError("structure_idx out of range")

    row = ann.iloc[structure_idx]
    smiles = _s(row.get("CanonicalSMILES"))
    formula = _s(row.get("MolecularFormula"))
    title = _s(row.get("Title"))
    inchikey = _s(row.get("InChIKey"))
    mol = Chem.MolFromSmiles(smiles) if smiles else None

    q_mz = np.asarray(spectrum.peaks.mz, dtype=float)
    q_int = np.asarray(spectrum.peaks.intensities, dtype=float)
    q_int = q_int / (q_int.max() or 1.0)
    order = np.argsort(q_mz)
    q_mz, q_int = q_mz[order], q_int[order]
    polarity = _polarity(spectrum)
    precursor = float(spectrum.get("precursor_mz") or 0)

    try:
        frags = fragmentation.generate(smiles, polarity, precursor, formula, 0)
    except Exception:
        frags = []
    # The scoring uses the top-150 Fragmine fragments; the explanation must use
    # the same prediction set.
    from deepmass.fragmentation.insilico import fragment_plausibility
    if frags:
        scored = sorted(
            ((fragment_plausibility(f), f) for f in frags),
            key=lambda item: -item[0])
        frags = [f for _s, f in scored[:mechanism.FRAGMINE_TOP_K]]
    frag_mz = np.asarray([f["mz"] for f in frags], dtype=float)
    frag_score = np.asarray([fragment_plausibility(f) for f in frags], dtype=float)

    candidate_groups = []
    if mol is not None:
        for name, smarts in fragmentation.FG_SMARTS.items():
            try:
                patt = Chem.MolFromSmarts(smarts)
                if patt is not None and mol.HasSubstructMatch(patt):
                    candidate_groups.append(name)
            except Exception:
                continue

    main_mz, main_int = mechanism.main_peaks(q_mz, q_int, precursor)
    feat = mechanism.candidate_features(
        mol, smiles, polarity, precursor, formula, q_mz, q_int,
        frag_mz=frag_mz, frag_score=frag_score,
        main_mz=main_mz, main_int=main_int)
    pairs = mechanism.match_pairs(feat["frag_mz"], q_mz)
    frag_of_peak = {oi: pi for pi, oi in pairs}

    # ---- observed peaks (matched first, then most intense) ------------------
    losses = feat["losses"]
    peak_rows = []
    for k in range(len(q_mz)):
        cls = losses[k] if k < len(losses) else -1
        pi = frag_of_peak.get(k)
        frag = frags[pi] if pi is not None and pi < len(frags) else None
        peak_rows.append({
            "index": int(k),
            "mz": round(float(q_mz[k]), 4),
            "intensity": round(float(q_int[k]), 4),
            "loss_mass": round(float(precursor - q_mz[k]), 4),
            "loss_class": int(cls),
            "loss_label": mechanism.loss_label(cls, language),
            "matched": k in feat["matched"],
            "frag_mz": round(float(feat["frag_mz"][pi]), 4) if pi is not None else None,
            "frag_composition": _composition(frag) if frag is not None else "",
            "frag_origin": ("single" if frag and frag.get("origin_single") else
                            "double" if frag and frag.get("origin_double") else
                            "loss-series" if frag else ""),
        })
    peaks_sorted = sorted(peak_rows, key=lambda p: (not p["matched"], -p["intensity"]))
    peaks_out = peaks_sorted[:10]

    # ---- neutral losses, functional groups, neighbour support --------------
    refs = md.get("reference")
    refs = list(refs) if refs is not None else []
    ref_meta = []
    for ref in refs:
        if ref is None or not hasattr(ref, "metadata"):
            continue
        smi = _s(ref.metadata.get("smiles"))
        if not smi:
            continue
        ref_meta.append(ref)

    cand_fp = None
    if mol is not None:
        from rdkit.Chem import AllChem, DataStructs
        try:
            cand_fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius=2)
        except Exception:
            cand_fp = None
    sims = []
    if cand_fp is not None:
        from rdkit.Chem import AllChem, DataStructs
        for ref in ref_meta:
            rmol = Chem.MolFromSmiles(_s(ref.metadata.get("smiles")))
            if rmol is None:
                sims.append(0.0)
                continue
            try:
                sims.append(float(DataStructs.FingerprintSimilarity(
                    cand_fp, AllChem.GetMorganFingerprintAsBitVect(rmol, radius=2))))
            except Exception:
                sims.append(0.0)
    else:
        sims = [0.0] * len(ref_meta)
    sims_arr = np.asarray(sims, dtype=float)
    top20 = np.argsort(-sims_arr)[:20] if len(sims_arr) else np.array([], dtype=int)

    ref_loss_sets = []
    for ri in top20:
        ref = ref_meta[int(ri)]
        rprec = float(ref.metadata.get("precursor_mz") or 0)
        _, _, ref_losses = mechanism.prepare_reference(ref, rprec)
        ref_loss_sets.append((int(ri), ref_losses, rprec))

    observed_classes = [c for c in sorted(set(x for x in losses if x >= 0))]
    loss_rows = []
    matched_idx = set(feat["matched"])
    for cls in observed_classes:
        idx = [k for k, c in enumerate(losses) if c == cls]
        groups = _loss_groups(mol, cls)
        predicted = any(k in matched_idx for k in idx)
        supported = bool(groups) and predicted
        with_loss = sum(1 for _ri, rl, _rp in ref_loss_sets if cls in rl)
        loss_rows.append({
            "class": int(cls),
            "label": mechanism.loss_label(cls, language),
            "mass": round(float(mechanism.LOSS_RULES[cls][0]), 4),
            "has_group": bool(groups),
            "groups": [_fg_label(g, language) for g in groups],
            "predicted": bool(predicted),
            "supported": bool(supported),
            "peaks": [{"mz": round(float(q_mz[k]), 4),
                       "intensity": round(float(q_int[k]), 4)} for k in idx],
            "n_peaks": len(idx),
            "neighbors_with": int(with_loss),
            "neighbors_total": int(len(ref_loss_sets)),
        })
    loss_rows.sort(key=lambda r: -r["n_peaks"])

    # ---- neighbour consistency --------------------------------------------
    from rdkit.Chem import AllChem, DataStructs
    from rdkit.Chem.Scaffolds import MurckoScaffold
    cand_scaf = MurckoScaffold.GetScaffoldForMol(mol) if mol is not None else None
    try:
        cand_scaf_fp = (AllChem.GetMorganFingerprintAsBitVect(cand_scaf, radius=2)
                        if cand_scaf is not None else None)
    except Exception:
        cand_scaf_fp = None
    neigh_rows = []
    agree_w = sw = 0.0
    scaf_sup_w = scaf_pen_w = scaf_sw = 0.0
    for ri in top20:
        ref = ref_meta[int(ri)]
        rprec = float(ref.metadata.get("precursor_mz") or 0)
        rmol = Chem.MolFromSmiles(_s(ref.metadata.get("smiles")))
        try:
            agree, sup, pen = mechanism.reference_consistency(
                mol, feat, q_mz, q_int, ref, None, rmol, rprec, float(sims_arr[ri]))
        except Exception:
            agree, sup, pen = 0.0, 0.0, 0.0
        rmz = np.asarray(ref.peaks.mz, dtype=float)
        shared = 0
        for m in q_mz:
            j = np.searchsorted(rmz, m - mechanism.TOL) if len(rmz) else 0
            if len(rmz) and j < len(rmz) and abs(rmz[j] - m) <= mechanism.TOL:
                shared += 1
        q_classes = set(observed_classes)
        r_classes = {mechanism.loss_class(rprec - x) for x in rmz}
        r_classes.discard(-1)
        common = sorted(q_classes & r_classes)
        scaf_sim = 0.0
        if cand_scaf_fp is not None and rmol is not None:
            try:
                ref_scaf = MurckoScaffold.GetScaffoldForMol(rmol)
                if ref_scaf is not None:
                    ref_scaf_fp = AllChem.GetMorganFingerprintAsBitVect(ref_scaf, radius=2)
                    scaf_sim = float(DataStructs.FingerprintSimilarity(
                        cand_scaf_fp, ref_scaf_fp))
            except Exception:
                scaf_sim = 0.0
        sim = float(sims_arr[ri])
        agree_w += sim * agree
        sw += sim
        w_scaf = sim * scaf_sim
        scaf_sup_w += w_scaf * sup
        scaf_pen_w += w_scaf * pen
        scaf_sw += w_scaf
        neigh_rows.append({
            "name": _s(ref.metadata.get("compound_name")) or _s(ref.metadata.get("smiles"))[:40],
            "sim": round(sim, 4),
            "scaffold_sim": round(scaf_sim, 4),
            "shared_peaks": int(shared),
            "shared_losses": [mechanism.loss_label(c, language) for c in common],
            "agreement": round(float(agree), 4),
            "support": round(float(sup), 4),
            "penalty": round(float(pen), 4),
        })
    neigh_rows.sort(key=lambda r: -r["sim"])
    computed_terms = {
        "fragmine_score": None,
        "spectral_cosine": round(float(feat["cos_score"]), 4),
        "idf_coverage": None,
        "observed_fraction": round(float(feat["frac_obs"]), 4),
        "loss_coverage": round(float(feat["loss"]), 4),
        "ref_agreement": round(agree_w / sw if sw else 0.0, 4),
        "scaffold_support": round(scaf_sup_w / scaf_sw if scaf_sw else 0.0, 4),
        "scaffold_penalty": round(scaf_pen_w / scaf_sw if scaf_sw else 0.0, 4),
    }

    structure_score_value = row.get("Structure Score")
    if "Structure Score" not in row.index:
        structure_score_value = row.get("SpecMatching Score")
    scores = {
        "formula": _f(row.get("Formula Score")),
        "structure": _f(structure_score_value),
        "consensus": _f(row.get("Consensus Score")),
        "base_raw": _f(row.get("Base DeepMASS_raw")),
        "raw": _f(row.get("DeepMASS_raw")),
        "multiplier": _f(row.get("Mechanism Multiplier")),
    }
    terms = {
        "fragmine_score": _f(row.get("Mechanism Fragmine Score")),
        "spectral_cosine": _f(row.get("Mechanism Spectral Cosine")),
        "idf_coverage": _f(row.get("Mechanism IDF Coverage")),
        "observed_fraction": _f(row.get("Mechanism Observed Fraction")),
        "loss_coverage": _f(row.get("Mechanism Loss Coverage")),
        "ref_agreement": _f(row.get("Mechanism Ref Agreement")),
        "scaffold_support": _f(row.get("Mechanism Scaffold Support")),
        "scaffold_penalty": _f(row.get("Mechanism Scaffold Penalty")),
        "mechanism_score": _f(row.get("Mechanism Evidence Score")),
        "multiplier": _f(row.get("Mechanism Multiplier")),
    }
    for key, value in computed_terms.items():
        if terms.get(key) is None:
            terms[key] = value
    for key, value in list(scores.items()):
        scores[key] = None if value is None else round(float(value), 4)
    for key, value in list(terms.items()):
        terms[key] = None if value is None else round(float(value), 4)

    return {
        "query": {
            "name": _s(md.get("compound_name")),
            "precursor_mz": round(precursor, 4),
            "polarity": polarity,
            "n_peaks": int(len(q_mz)),
            "formula": _s(md.get("formula")),
        },
        "candidate": {
            "index": int(structure_idx),
            "title": title,
            "formula": formula,
            "smiles": smiles,
            "inchikey": inchikey,
            "functional_groups": candidate_groups,
            "scores": scores,
        },
        "terms": terms,
        "fragments": {
            "n_predicted": int(len(feat["frag_mz"])),
            "n_matched": int(len(feat["matched"])),
            "n_query_peaks": int(len(peak_rows)),
            "n_query_matched": int(sum(1 for p in peak_rows if p["matched"])),
        },
        "peaks": peaks_out,
        "losses": loss_rows,
        "neighbors": neigh_rows[:10],
        "observed_loss_classes": [mechanism.loss_label(c, language) for c in observed_classes],
        "observed_loss_classes_en": [mechanism.loss_label(c, "en") for c in observed_classes],
        "allowed_mz": sorted({round(float(x), 4) for x in (
            list(q_mz)
            + [p["frag_mz"] for p in peak_rows if p["frag_mz"] is not None]
            + [mechanism.LOSS_RULES[c][0] for c in observed_classes]
            + [precursor]
        )}),
    }


def evidence_query_text(ev: dict) -> str:
    """Retrieval query built only from the observed evidence and candidate groups."""
    parts = [
        ev["query"].get("polarity", ""),
        ev["candidate"].get("formula", ""),
    ]
    groups = [g.replace("_", " ") for g in ev["candidate"].get("functional_groups") or []]
    if groups:
        parts.append("functional group " + " ".join(sorted(groups)))
    losses = ev.get("observed_loss_classes_en") or []
    if losses:
        parts.append("neutral loss " + " ".join(losses))
    peaks = [f"m/z {p['mz']}" for p in ev.get("peaks", []) if p.get("matched")][:6]
    parts.extend(peaks)
    return " ".join(x for x in parts if x)
