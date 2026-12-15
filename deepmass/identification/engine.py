# -*- coding: utf-8 -*-
"""DeepMASS identification engine and resource loader.

``identify_unknown`` keeps the original deepmass call signature and score
semantics so existing scripts remain valid.  ``mechanism=True`` opts into the
v3 mechanism multiplier and adds auditable columns; the base score is always
preserved in ``Base Structure Score``.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd

from deepmass.io.pickle_utils import load_pickle
from deepmass.paths import (DB_NAME, INDEX_NAMES, MODEL_NAMES, REFERENCE_NAMES,
                            data_dir as default_data_dir,
                            model_dir as default_model_dir)
from deepmass.chemistry.candidates import search_from_database, search_from_pubchem
from deepmass.chemistry.formula import calc_formula_score
from deepmass.identification.legacy import (
    calc_deepmass_score,
    calc_deepmass_score_mechanism,
)
from deepmass.identification.specmatching import match_spectrum as spec_match_spectrum

MECHANISM_COLUMNS = {
    "loss_coverage": "Mechanism Loss Coverage",
    "observed_fraction": "Mechanism Observed Fraction",
    "idf_coverage": "Mechanism IDF Coverage",
    "spectral_cosine": "Mechanism Spectral Cosine",
    "log_likelihood": "Mechanism Peak LogLikelihood",
    "peak_win": "Mechanism Peak Win Fraction",
    "predicted_fragments": "Mechanism Predicted Fragments",
    "predicted_score_precision": "Mechanism Predicted Score Precision",
    "top5_coverage": "Mechanism Top5 Coverage",
    "fragmine_corr": "Mechanism Fragmine Correlation",
    "fragmine_matches": "Mechanism Fragmine Matched Ions",
    "fragmine_mean_best": "Mechanism Fragmine Mean Best",
    "fragmine_score": "Mechanism Fragmine Score",
    "ref_agreement": "Mechanism Ref Agreement",
    "scaffold_support": "Mechanism Scaffold Support",
    "scaffold_penalty": "Mechanism Scaffold Penalty",
    "mechanism_score": "Mechanism Evidence Score",
    "multiplier": "Mechanism Multiplier",
    "base_raw": "Base DeepMASS_raw",
}


def polarity_of(s) -> str:
    value = (s.metadata or {}).get("ionmode", "positive") or "positive"
    return "negative" if "negative" in str(value).lower() else "positive"


@dataclass
class DeepMASSResources:
    database: pd.DataFrame
    models: dict = field(default_factory=dict)
    indexes: dict = field(default_factory=dict)
    references: dict = field(default_factory=dict)
    precursors: dict = field(default_factory=dict)
    data_dir: Path | None = None
    model_dir: Path | None = None

    def for_polarity(self, polarity: str):
        if polarity not in self.models:
            raise KeyError(f"resources for polarity {polarity!r} are not loaded")
        return (self.indexes[polarity], self.models[polarity],
                self.references[polarity], self.database)


def load_resources(polarities: Iterable[str] = ("positive", "negative"),
                   data_dir: str | Path | None = None,
                   model_dir: str | Path | None = None,
                   load_models: bool = True,
                   load_indexes: bool = True,
                   load_references: bool = True,
                   verbose: bool = True) -> DeepMASSResources:
    """Load the shared reference database, Spec2Vec models and HNSW indexes."""
    from gensim.models import Word2Vec
    from deepmass.io.hnsw import load_index

    data_path = Path(data_dir) if data_dir else default_data_dir()
    model_path = Path(model_dir) if model_dir else default_model_dir()

    db_file = data_path / DB_NAME
    if not db_file.exists():
        raise FileNotFoundError(
            f"Structure database not found: {db_file}. "
            "Put DeepMassStructureDB-v1.1.csv.gz in data/nist or data/opensource.")
    database = pd.read_csv(db_file)

    resources = DeepMASSResources(database=database, data_dir=data_path,
                                  model_dir=model_path)
    for polarity in polarities:
        if load_models:
            model_file = model_path / MODEL_NAMES[polarity]
            if not model_file.exists():
                raise FileNotFoundError(f"Spec2Vec model not found: {model_file}")
            if verbose:
                print(f"[resources] loading {polarity} model ...", flush=True)
            resources.models[polarity] = Word2Vec.load(str(model_file))
        if load_indexes:
            index_file = data_path / INDEX_NAMES[polarity]
            if not index_file.exists():
                raise FileNotFoundError(f"HNSW index not found: {index_file}")
            if verbose:
                print(f"[resources] loading {polarity} index ...", flush=True)
            resources.indexes[polarity] = load_index(index_file, dim=300)
        if load_references:
            ref_file = data_path / REFERENCE_NAMES[polarity]
            if not ref_file.exists():
                raise FileNotFoundError(f"Reference spectra not found: {ref_file}")
            if verbose:
                print(f"[resources] loading {polarity} references ...", flush=True)
            refs = load_pickle(ref_file)
            resources.references[polarity] = np.array(refs)
            resources.precursors[polarity] = np.array(
                [s.get("precursor_mz") for s in resources.references[polarity]])
    return resources


def identify_unknown(s, p, model, references, database, *,
                     mechanism: bool = False,
                     allow_pubchem: bool = True):
    """Annotate one spectrum.

    ``mechanism=False`` reproduces the original GUI exactly (un-normalised
    structure score, original nine columns).  ``mechanism=True`` applies the v3
    multiplier and writes the mechanism audit columns.
    """
    s = search_from_database(s, database, ppm=50)
    candidate = s.get('annotation')
    if candidate is None and allow_pubchem:
        try:
            s = search_from_pubchem(s, ppm=50)
        except Exception:
            return s

    candidate = s.get('annotation')
    if candidate is None:
        return s

    formula_score = calc_formula_score(s)

    if not mechanism:
        structure_score, reference_spectrum = calc_deepmass_score(s, p, model, references)
        if structure_score is None:
            return s
        for i in candidate.index:
            k = candidate.loc[i, 'InChIKey']
            f = candidate.loc[i, 'MolecularFormula']
            candidate.loc[i, 'Formula Score'] = formula_score[f]
            candidate.loc[i, 'Structure Score'] = structure_score[k]
            candidate.loc[i, 'Consensus Score'] = (
                0.3 * formula_score[f] + 0.7 * structure_score[k])
        candidate = candidate.sort_values('Consensus Score', ignore_index=True,
                                          ascending=False)
        s.set('annotation', candidate)
        s.set('reference', reference_spectrum)
        return s

    structure_score, structure_raw, reference_spectrum, extras = \
        calc_deepmass_score_mechanism(s, p, model, references)
    if structure_score is None:
        return s

    for i in candidate.index:
        k = candidate.loc[i, 'InChIKey']
        f = candidate.loc[i, 'MolecularFormula']
        candidate.loc[i, 'Formula Score'] = formula_score[f]
        candidate.loc[i, 'Base Structure Score'] = extras["base_structure_score"][i]
        candidate.loc[i, 'Structure Score'] = structure_score[k]
        candidate.loc[i, 'DeepMASS_raw'] = structure_raw[k]
        candidate.loc[i, 'Consensus Score'] = (
            0.3 * formula_score[f] + 0.7 * structure_score[k])
        for key, column in MECHANISM_COLUMNS.items():
            if key in extras:
                candidate.loc[i, column] = extras[key][i]
    candidate = candidate.sort_values('Consensus Score', ignore_index=True,
                                      ascending=False)
    s.set('annotation', candidate)
    s.set('reference', reference_spectrum)
    return s


def identify_spectrum(s, resources: DeepMASSResources, *, mechanism: bool = False,
                      allow_pubchem: bool = True):
    polarity = polarity_of(s)
    p, model, references, database = resources.for_polarity(polarity)
    return identify_unknown(s, p, model, references, database,
                            mechanism=mechanism, allow_pubchem=allow_pubchem)


def match_spectrum(s, precursors, references, database, *, allow_pubchem: bool = True):
    """SpecMatching spectral matching (ms_entropy method without SpecSNR).

    ``precursors`` is accepted for compatibility with the historic signature;
    the matching implementation lives in :mod:`deepmass.identification.specmatching`.
    """
    return spec_match_spectrum(
        s, references, database, precursors=precursors,
        allow_pubchem=allow_pubchem)


def match_spectrum_with_resources(s, resources: DeepMASSResources, *,
                                  allow_pubchem: bool = True):
    polarity = polarity_of(s)
    return match_spectrum(s, resources.precursors[polarity],
                          resources.references[polarity],
                          resources.database, allow_pubchem=allow_pubchem)

