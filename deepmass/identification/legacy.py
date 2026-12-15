# -*- coding: utf-8 -*-
"""deepmass structure score, preserved numerically from the original version.

The original GUI computed an un-normalised structure score.  The first public
function here (``calc_deepmass_score``) reproduces it exactly, including the
reference-neighbour selection and the top-20 fingerprint weighting.  A second
function adds the mechanism-compatibility layer while keeping the original
base score visible.
"""
from __future__ import annotations

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, DataStructs
from sklearn.metrics.pairwise import cosine_similarity

from spec2vec import SpectrumDocument
from spec2vec.vector_operations import calc_vector

from deepmass.identification import mechanism_score


def check_inputs(s):
    if s.get('annotation') is None:
        return False
    elif s.get('parent_mass') is None:
        return False
    elif s.get('precursor_mz') is None:
        return False
    else:
        return True


def _prepare_neighbors(s, p, model, references):
    """Run the upstream HNSW/vector/fingerprint preparation once."""
    get_fp = lambda x: AllChem.GetMorganFingerprintAsBitVect(x, radius=2)
    candidate_mol = [Chem.MolFromSmiles(smi) for smi in s.get('annotation')['CanonicalSMILES']]
    query_vector = calc_vector(model, SpectrumDocument(s, n_decimals=2),
                               allowed_missing_percentage=100)
    xq = np.array(query_vector).astype('float32')
    I, D = p.knn_query(xq, 300)

    raw_reference_spectrum = np.array(references)[I[0, :]]
    raw_reference_vector = np.array(p.get_items(I[0, :]))
    valid_indices = [i for i, rec in enumerate(raw_reference_spectrum)
                     if rec.get('smiles') is not None]
    reference_spectrum = raw_reference_spectrum[valid_indices]
    reference_vector = raw_reference_vector[valid_indices]
    reference_smile = [rec.metadata['smiles'] for rec in reference_spectrum]

    k, reference_fp = [], []
    for i, smi in enumerate(reference_smile):
        try:
            m = Chem.MolFromSmiles(smi)
            reference_fp.append(get_fp(m))
            k.append(i)
        except Exception:
            pass
    if len(k) != len(reference_smile):
        k = np.array(k)
        reference_smile = np.array(reference_smile)[k]
        reference_spectrum = np.asarray(reference_spectrum, dtype=object)[k]
        reference_vector = np.array(reference_vector)[k, :]

    return {
        "candidate_mol": candidate_mol,
        "query_vector": query_vector,
        "reference_spectrum": reference_spectrum,
        "reference_vector": reference_vector,
        "reference_smile": reference_smile,
        "reference_fp": reference_fp,
        "get_fp": get_fp,
    }


def _candidate_similarities(candidate_fp, neighbors):
    get_sim = lambda x, y: DataStructs.FingerprintSimilarity(x, y)
    get_corr = lambda x, y: cosine_similarity([x], [y])[0][0]
    vecsim = np.array([get_corr(neighbors["query_vector"], v)
                       for v in neighbors["reference_vector"]])
    fpsim = np.array([get_sim(candidate_fp, fp) for fp in neighbors["reference_fp"]])
    return vecsim, fpsim


def calc_deepmass_score(s, p, model, references):
    """Original DeepMASS score (un-normalised), used for legacy output."""
    if not check_inputs(s):
        return None, None

    neighbors = _prepare_neighbors(s, p, model, references)
    if len(neighbors["candidate_mol"]) == 0:
        return None, None

    get_fp = neighbors["get_fp"]
    deepmass_score = []
    for mol in neighbors["candidate_mol"]:
        if mol is None:
            # The upstream GUI would fail on an unparsable candidate; the
            # database is pre-filtered, so this only guards corrupt input.
            deepmass_score.append(0.0)
            continue
        candidate_fp_i = get_fp(mol)
        candidate_vecsim_i, candidate_fpsim_i = _candidate_similarities(
            candidate_fp_i, neighbors)
        top20 = np.argsort(-np.array(candidate_fpsim_i))[:20]
        candidate_score_i = np.sqrt(
            np.sum(candidate_vecsim_i[top20] * candidate_fpsim_i[top20]))
        deepmass_score.append(candidate_score_i / 20)

    deepmass_score = np.array(deepmass_score)
    deepmass_score = dict(zip(s.get('annotation')['InChIKey'], deepmass_score))
    return deepmass_score, neighbors["reference_spectrum"]


def calc_deepmass_score_mechanism(s, p, model, references):
    """Base score plus the mechanism multiplier.

    Returns ``(score_norm, score_raw, reference_spectrum, extras)``.  The base
    score (``candidate_score_i / 20``) and every mechanism term are attached to
    ``extras`` so the caller can write the auditable CSV columns.
    """
    if not check_inputs(s):
        return None, None, None, None

    neighbors = _prepare_neighbors(s, p, model, references)
    if len(neighbors["candidate_mol"]) == 0:
        return None, None, None, None

    score_norm, score_raw, extras = mechanism_score.score_candidates(s, neighbors)
    score_norm = dict(zip(s.get('annotation')['InChIKey'], score_norm))
    score_raw = dict(zip(s.get('annotation')['InChIKey'], score_raw))
    return score_norm, score_raw, neighbors["reference_spectrum"], extras


def calc_multiomics_score(s, association_data):
    associated_id = s.get('associated_gene')
    if associated_id is None:
        return None, None
    else:
        get_fp = lambda x: AllChem.GetMorganFingerprintAsBitVect(x, radius=2)
        get_sim = lambda x, y: DataStructs.FingerprintSimilarity(x, y)
        associated_id = associated_id.split(',')

    associated_smiles = []
    for gene in associated_id:
        j = np.where(association_data['Gene Name'] == gene)[0]
        if len(j) > 0:
            for jj in j:
                associated_smiles += list(association_data.loc[jj, 'Association SMILES'])
    associated_smiles = np.array(associated_smiles)

    if s.get('smiles') is not None:
        try:
            true_molwt = AllChem.CalcExactMolWt(Chem.MolFromSmiles(s.get('smiles')))
            associated_molwt = np.array([AllChem.CalcExactMolWt(Chem.MolFromSmiles(s))
                                         for s in associated_smiles])
            k = np.where(associated_molwt != true_molwt)[0]
            associated_smiles = associated_smiles[k]
        except Exception:
            pass
    if len(associated_smiles) == 0:
        return None, None

    k, associated_fp = [], []
    for i, smi in enumerate(associated_smiles):
        try:
            mol = Chem.MolFromSmiles(smi)
            associated_fp.append(get_fp(mol))
            k.append(i)
        except Exception:
            pass

    multiomics_score = []
    candidate_mol = [Chem.MolFromSmiles(smi) for smi in s.get('annotation')['CanonicalSMILES']]
    for candidate in candidate_mol:
        try:
            candidate_fp_i = get_fp(candidate)
        except Exception:
            multiomics_score.append(0)
            continue

        candidate_fpsim_i = np.array([get_sim(candidate_fp_i, fp_) for fp_ in associated_fp])
        top5 = np.argsort(-candidate_fpsim_i)[:5]
        candidate_score_i = np.sum(candidate_fpsim_i[top5])
        multiomics_score.append(candidate_score_i / 5)
    multiomics_score = np.array(multiomics_score)
    multiomics_score /= np.max(multiomics_score)
    multiomics_score = dict(zip(s.get('annotation')['InChIKey'], multiomics_score))
    return multiomics_score
