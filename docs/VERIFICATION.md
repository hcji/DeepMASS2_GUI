# Verification report

Date: 2026-12-12

## 1. Refactor equivalence (original GUI vs new core)

Environment: conda env `DeepMASS`
(Python 3.10, numpy 1.24.3, pandas 2.0.3, scikit-learn 1.1.3, matchms 0.24.0,
ms_entropy 1.5.3, spec2vec 0.8.0, gensim 4.3.2, hnswlib 0.7.0, RDKit 2023.09.5).

Protocol:

1. Run the pristine v2.0 core (`core.main.identify_unknown`) on the
   CASMI regression file, offline, with CDK formula masses summed in
   atomic-number order.
2. Run the refactored `deepmass` core on the same spectra and settings.
3. Compare the saved CSVs byte for byte.

Result: **40/40 spectra byte-identical** (structure score, formula score,
consensus score, candidate order, filenames).

Command used for the 40-spectrum check:

```bat
:: A JVM is only needed to run the pristine original GUI baseline.
set DEEPMASS_LEGACY_CHECKOUT=<原版 DeepMASS 代码目录>
python tests\run_legacy_baseline.py --data data\nist --model model ^
  --input examples\all_casmi\all_casmi.mgf --output temp\equiv_legacy --limit 40

python -m deepmass.cli identify --input examples\all_casmi\all_casmi.mgf ^
  --output temp\equiv_new --quiet --polarity both --limit 40 --legacy
```

Automated tests: **8 passed, 1 skipped** (`python -m pytest tests -q`),
including a headless PyQt desktop-GUI construction test.  The skipped test is
the original-GUI byte-identity baseline, which needs an external JVM; the
refactored core itself has no JVM/CDK dependency.

Notes:

- `hnswlib` 0.6.2 (the original release environment) and 0.7.0 can return
  slightly different approximate neighbours; the comparison above runs both
  implementations in the same environment, which isolates the refactor.
- Formula mass, isotope patterns and isotope similarity are now pure Python
  (`deepmass/chemistry/isotopes.py`), using CDK 2.2's isotope table and
  algorithm; the runtime no longer needs a JVM, CDK jar or JPype.  The
  automated 2-spectrum byte-identical test passes with this implementation;
  the 40/40 run above was made before the JVM removal and can be repeated by
  providing a JDK for the original baseline.
- PubChem is disabled on both sides for the equivalence run. The new CLI is
  offline by default; `--online` restores the original fallback.

## 2. Mechanism scoring

`--mechanism` uses the **Fragmine variable set**.  It keeps the same principle
as the DeepMASS mechanism score — within-list percentile ranks combined by a
fixed weight vector — but replaces the frozen variables with fragmine's
candidate-ranking views:

- the candidate structure generates theoretical fragments; deterministic
  plausibility ranks them and the top **150** are used for the fragment views;
- spectral cosine, IDF competition coverage and observed fraction are computed
  on main peaks (>=5%, top 20, precursor removed);
- the fragment views are combined with the integer ratio `6 / 2 / 1`
  (approximating the MSMine 2.5617 / 0.8359 / 0.4453 weights) into a 0–1
  `frag_score`;
- mechanism evidence is added from the same fragments:
  - named neutral-loss coverage requires the structural unit **and** a predicted
    product ion;
  - reference agreement measures explained query/reference shared peaks;
  - scaffold support/penalty weights reference loss-class consistency by the
    shared Murcko scaffold;
- the multiplier is
  `M = 1 + 0.10·frag_score + 0.15·r_loss + 0.10·r_agree
  + 0.05·r_scaffold_support − 0.025·r_scaffold_penalty`
  (standalone; weights tuned on NIST26 dev with 5-fold CV);
- **no mined tables, no analogue propagation, no evidence provenance**.

The project exposes only Legacy and Mechanism (Fragmine-Mechanism).  Historical
frozen numbers are kept for comparison, not as a selectable mode.

| dataset | 历史 frozen top-1 | Fragmine-only top-1 | Fragmine-Mechanism top-1 |
|---|---:|---:|---:|
| CASMI (499) | 0.5892 | 0.5731 | 0.5832 |
| Anticancer (156) | 0.3974 | **0.4615** | 0.4295 |

Adding mechanism evidence recovers most of the CASMI loss of the fragment-only
ranker while retaining a +3.2 pp Anticancer gain.  The mechanism base score
matches the legacy base score exactly (`test_mechanism_preserves_base_score`).

## 3. Agent

- Evidence extraction runs the same scoring code as the ranking
  (top-150 Fragmine fragments, matches, losses, neighbours), so the narrative
  and the CSV cannot disagree.
- Retrieval: TF-IDF cosine + structural lookup on neutral-loss mass (±0.05 Da),
  fragment m/z (±0.02 Da, ≥100 Da) and functional-group tokens, over the
  skill-document knowledge base (`data/mechanism_kb/docs.jsonl`).
- The statistical mining pipeline and its tables/rules have been removed.
- Local Qwen2.5-1.5B GGUF, 6.2 s for the first generation on CPU in this
  environment; cached afterwards. Without the model the deterministic
  four-section draft is returned with `available=false`.

## 4. Known limits

- The equivalence check covers 40 CASMI spectra; the full 499-spectrum run is
  supported by the same script but takes about an hour because each spectrum
  scores all formula candidates.

