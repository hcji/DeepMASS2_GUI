# -*- coding: utf-8 -*-
"""Fragmine-Mechanism scoring for DeepMASS candidates.

The candidate structure is first explained by fragmine-style structural
fragments (top-150 by deterministic plausibility).  Four evidence groups are
computed inside the candidate list:

* fragment explanation: spectral cosine, IDF competition coverage, observed
  fraction;
* neutral-loss mechanism: named loss + required structural unit + predicted
  product ion;
* reference agreement: candidate explains peaks shared with reference
  neighbours;
* common-scaffold support/penalty: reference loss classes weighted by the
  candidate/reference Murcko scaffold similarity.

Every term is converted to a within-list percentile rank and combined into a
single multiplier on the original DeepMASS structure raw score.  Statistical
mining outputs and analogue propagation are deliberately not used.
"""
from __future__ import annotations

import numpy as np
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold
from scipy.stats import rankdata

from deepmass.identification import mechanism


def _pct(values):
    arr = np.asarray(values, dtype=float)
    if len(arr) <= 1:
        return np.zeros(len(arr))
    return (rankdata(arr) - 1) / (len(arr) - 1)


def _polarity(s) -> str:
    value = (s.metadata or {}).get("ionmode", "positive") or "positive"
    return "negative" if "negative" in str(value).lower() else "positive"


def score_candidates(s, neighbors):
    """Return ``(normalised, adjusted_raw, extras)`` for the candidate order."""
    annotation = s.get('annotation')
    candidate_mol = neighbors["candidate_mol"]
    reference_spectrum = neighbors["reference_spectrum"]
    reference_vector = neighbors["reference_vector"]

    q_mz = np.asarray(s.peaks.mz, dtype=float)
    q_int = np.asarray(s.peaks.intensities, dtype=float)
    q_int = q_int / (q_int.max() or 1.0)
    order = np.argsort(q_mz)
    q_mz, q_int = q_mz[order], q_int[order]
    polarity = _polarity(s)
    precursor = float(s.get('precursor_mz') or 0)
    main_mz, main_int = mechanism.main_peaks(q_mz, q_int, precursor)

    from sklearn.metrics.pairwise import cosine_similarity
    get_corr = lambda x, y: cosine_similarity([x], [y])[0][0]
    from rdkit.Chem import DataStructs

    ref_frag_cache, ref_mol_cache, ref_peak_cache, ref_scaf_cache = {}, {}, {}, {}

    def ref_fragments(ri):
        if ri not in ref_frag_cache:
            ref = reference_spectrum[ri]
            smi = ref.metadata.get("smiles")
            rp = float(ref.metadata.get("precursor_mz") or 0)
            rf = ref.metadata.get("formula") or ""
            fmz = mechanism.fragment_mz(smi, polarity, rp, rf) if smi else np.array([])
            ref_frag_cache[ri] = (fmz, rp, Chem.MolFromSmiles(smi) if smi else None)
        return ref_frag_cache[ri]

    def ref_peaks(ri):
        if ri not in ref_peak_cache:
            ref = reference_spectrum[ri]
            rp = float(ref.metadata.get("precursor_mz") or 0)
            ref_peak_cache[ri] = mechanism.prepare_reference(ref, rp)
        return ref_peak_cache[ri]

    def ref_scaffold_fp(ri):
        if ri not in ref_scaf_cache:
            ref = reference_spectrum[ri]
            rsmi = ref.metadata.get("smiles") if ref is not None else None
            mol = Chem.MolFromSmiles(rsmi) if rsmi else None
            scaf = MurckoScaffold.GetScaffoldForMol(mol) if mol is not None else None
            ref_scaf_cache[ri] = (neighbors["get_fp"](scaf)
                                  if scaf is not None else None)
        return ref_scaf_cache[ri]

    base_f, base_raw = [], []
    m_loss, m_frac, m_precscore, m_cos = [], [], [], []
    m_best, m_npred = [], []
    m_top5, m_corr, m_nmatch, m_meanbest = [], [], [], []
    m_agree, m_scaf_sup, m_scaf_pen = [], [], []
    smi_col = annotation.columns.get_loc("CanonicalSMILES")
    formula_col = annotation.columns.get_loc("MolecularFormula")

    def ref_similarities(candidate_fp):
        vecsim = np.array([get_corr(neighbors["query_vector"], v) for v in reference_vector])
        fpsim = np.array([DataStructs.FingerprintSimilarity(candidate_fp, fp)
                          for fp in neighbors["reference_fp"]])
        return vecsim, fpsim

    for i in range(len(candidate_mol)):
        mol = candidate_mol[i]
        smi = str(annotation.iloc[i, smi_col])
        formula = annotation.iloc[i, formula_col]
        formula = "" if formula is None or (
            isinstance(formula, float) and np.isnan(formula)) else str(formula)
        try:
            candidate_fp_i = neighbors["get_fp"](mol)
        except Exception:
            candidate_fp_i = None
        if candidate_fp_i is None:
            base_f.append(0.0)
            base_raw.append(0.0)
            for arr in (m_loss, m_frac, m_precscore, m_cos, m_agree,
                        m_scaf_sup, m_scaf_pen):
                arr.append(0.0)
            m_best.append(np.zeros(len(main_mz)))
            m_npred.append(0)
            m_top5.append(0.0)
            m_corr.append(0.0)
            m_nmatch.append(0)
            m_meanbest.append(0.0)
            continue

        vecsim, fpsim = ref_similarities(candidate_fp_i)
        top20 = np.argsort(-fpsim)[:20]
        candidate_score_i = np.sqrt(np.sum(vecsim[top20] * fpsim[top20]))
        base_f.append(float(candidate_score_i) / 20.0)
        base_raw.append(float(candidate_score_i))

        try:
            rank_mz, rank_score = mechanism.fragment_table(
                smi, polarity, precursor, formula,
                top_k=mechanism.FRAGMINE_TOP_K)
            rank_feat = mechanism.candidate_features(
                mol, smi, polarity, precursor, formula, q_mz, q_int,
                frag_mz=rank_mz, frag_score=rank_score,
                main_mz=main_mz, main_int=main_int)
        except Exception:
            rank_feat = {"frag_mz": np.array([]), "loss": 0.0,
                         "best": np.zeros(len(main_mz)), "frac_obs": 0.0,
                         "prec_score": 0.0, "cos_score": 0.0,
                         "n_match": 0, "n_pred": 0, "top5_cov": 0.0,
                         "corr_obs": 0.0, "mean_best": 0.0}

        cand_scaf = MurckoScaffold.GetScaffoldForMol(mol)
        cand_scaf_fp = (neighbors["get_fp"](cand_scaf)
                        if cand_scaf is not None else None)
        agree_w = sw = 0.0
        scaf_sup_w = scaf_pen_w = scaf_sw = 0.0
        for ri in top20:
            ref = reference_spectrum[ri]
            if ref is None:
                continue
            rsmi = ref.metadata.get("smiles")
            rprec = float(ref.metadata.get("precursor_mz") or 0)
            if ri not in ref_mol_cache:
                ref_mol_cache[ri] = Chem.MolFromSmiles(rsmi) if rsmi else None
            try:
                a, sp, pn = mechanism.reference_consistency(
                    mol, rank_feat, q_mz, q_int, ref, None, ref_mol_cache[ri],
                    rprec, float(fpsim[ri]), ref_peaks=ref_peaks(ri),
                    ref_frag_fn=lambda _ri=ri: ref_fragments(_ri)[0])
            except Exception:
                a = sp = pn = 0.0
            w = float(fpsim[ri])
            agree_w += w * a
            sw += w
            scaf_sim = 0.0
            if cand_scaf_fp is not None:
                ref_scaf_fp = ref_scaffold_fp(ri)
                if ref_scaf_fp is not None:
                    scaf_sim = float(DataStructs.FingerprintSimilarity(
                        cand_scaf_fp, ref_scaf_fp))
            w_scaf = w * scaf_sim
            scaf_sup_w += w_scaf * sp
            scaf_pen_w += w_scaf * pn
            scaf_sw += w_scaf

        m_loss.append(rank_feat["loss"])
        m_frac.append(rank_feat["frac_obs"])
        m_precscore.append(rank_feat["prec_score"])
        m_cos.append(rank_feat["cos_score"])
        m_best.append(rank_feat["best"])
        m_npred.append(len(rank_feat["frag_mz"]))
        m_top5.append(rank_feat.get("top5_cov", 0.0))
        m_corr.append(rank_feat.get("corr_obs", 0.0))
        m_nmatch.append(rank_feat.get("n_match", 0))
        m_meanbest.append(rank_feat.get("mean_best", 0.0))
        m_agree.append(agree_w / sw if sw else 0.0)
        m_scaf_sup.append(scaf_sup_w / scaf_sw if scaf_sw else 0.0)
        m_scaf_pen.append(scaf_pen_w / scaf_sw if scaf_sw else 0.0)

    if m_best:
        S = np.vstack(m_best)
        n_expl = (S > 0).sum(axis=0)
        idf = np.log((S.shape[0] + 1.0) / (n_expl + 1.0))
        zsum = max(1e-9, float((main_int * idf).sum()))
        m_idf = (main_int[None, :] * idf[None, :]
                 * np.clip(S, 0.0, 1.0)).sum(axis=1) / zsum
        mean_s = S.mean(axis=0)
        m_loglik = (main_int[None, :]
                    * np.log((S + 1e-6) / (mean_s + 1e-6))).sum(axis=1)
        m_win = (main_int[None, :]
                 * (S >= S.max(axis=0) - 1e-12)).sum(axis=1)
    else:
        m_idf = np.zeros(0)
        m_loglik = np.zeros(0)
        m_win = np.zeros(0)

    r_loss = _pct(m_loss)
    r_frac, r_idf = _pct(m_frac), _pct(m_idf)
    r_cos = _pct(m_cos)
    r_agree = _pct(m_agree)
    r_scaf_sup, r_scaf_pen = _pct(m_scaf_sup), _pct(m_scaf_pen)

    w_cos, w_idf, w_frac = mechanism.FRAGMINE_VIEW_WEIGHTS
    w_sum = w_cos + w_idf + w_frac
    fragmine_score = (w_cos * r_cos + w_idf * r_idf
                      + w_frac * r_frac) / w_sum

    w = mechanism.FRAGMINE_MECH_WEIGHTS
    mechanism_score = (w["loss"] * r_loss + w["agree"] * r_agree
                       + w["support"] * r_scaf_sup
                       + w["penalty"] * r_scaf_pen)
    mult = 1.0 + w["frag"] * fragmine_score + mechanism_score
    adjusted = np.asarray(base_raw, dtype=float) * mult
    normalized = adjusted / (np.max(adjusted) + 10 ** -10) if len(adjusted) else adjusted

    extras = {
        "base_structure_score": np.asarray(base_f, dtype=float),
        "base_raw": np.asarray(base_raw, dtype=float),
        "loss_coverage": np.asarray(m_loss, dtype=float),
        "observed_fraction": np.asarray(m_frac, dtype=float),
        "idf_coverage": np.asarray(m_idf, dtype=float),
        "spectral_cosine": np.asarray(m_cos, dtype=float),
        "log_likelihood": np.asarray(m_loglik, dtype=float),
        "peak_win": np.asarray(m_win, dtype=float),
        "predicted_fragments": np.asarray(m_npred, dtype=int),
        "predicted_score_precision": np.asarray(m_precscore, dtype=float),
        "top5_coverage": np.asarray(m_top5, dtype=float),
        "fragmine_corr": np.asarray(m_corr, dtype=float),
        "fragmine_matches": np.asarray(m_nmatch, dtype=int),
        "fragmine_mean_best": np.asarray(m_meanbest, dtype=float),
        "fragmine_score": np.asarray(fragmine_score, dtype=float),
        "ref_agreement": np.asarray(m_agree, dtype=float),
        "scaffold_support": np.asarray(m_scaf_sup, dtype=float),
        "scaffold_penalty": np.asarray(m_scaf_pen, dtype=float),
        "mechanism_score": np.asarray(mechanism_score, dtype=float),
        "multiplier": np.asarray(mult, dtype=float),
    }
    return normalized, adjusted, extras
