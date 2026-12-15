---
name: magma-insilico-fragmentation
description: Reproduce, explain, or apply MAGMa / MAGMa-plus in-silico fragmentation to MS/MS spectra. Use when asked about MAGMa, MAGMa-plus, MAGMa FragmentEngine, in silico fragmentation, 理论碎片, 碎片枚举, 碎片离子预测, 断键碎片, 氢位移, fragment ion enumeration, bond-cleavage fragmenter, fragment mass/H-shift variants, MAGMa scoring, or how to predict fragment ions from a SMILES structure and match them to peaks. Also use when porting, validating, debugging, or comparing MAGMa against MS-DIAL / MetFrag, or when interpreting MAGMa coverage / fragment assignments. Triggers include MAGMa, MAGMa-plus, fragmentation_py.py, FragmentEngine, in silico fragmentation, in-silico fragmentation, theoretical fragments, fragment enumeration, bond breaks, H shift, deltaH, [X+H], missingfragmentpenalty, fragment coverage.
---

# MAGMa / MAGMa-plus In-Silico Fragmentation

## 1. What this skill is for

Predict fragment ions from a structure with the MAGMa algorithm, match them to
an MS/MS peak list, and interpret the resulting assignments/coverage.

Use it for:

- structure -> theoretical fragment ions (m/z, formula, SMILES, bond breaks,
  H shift);
- structure + peak list -> per-peak MAGMa assignment and coverage;
- reproducing MAGMa / MAGMa-plus fragmentation behavior;
- explaining why a peak is or is not explained by MAGMa;
- comparing MAGMa with MS-DIAL, MetFrag or another fragmenter.

Do not use it for:

- fragment intensity prediction (MAGMa does not model intensity);
- reaction mechanisms / rearrangement products (it enumerates bond cuts plus
  H shifts, not chemistry);
- adduct-specific fragment chemistry (`[M+Na]+`, `[M+NH4]+`, ...); the model is
  built around `[M+H]+` / `[M-H]-` and charge 1;
- claiming that an assignment is chemically correct just because it matches;
  MAGMa over-generates fragments.

## 3. The algorithm, exactly

### 3.1 Fragment enumeration

Start from the whole molecule (bitmask of all atoms). For up to
`max_broken_bonds` rounds:

1. for each current fragment and each atom in it, remove that atom;
2. keep every connected component reachable from the removed atom's remaining
   neighbours (`extend`);
3. for each new component, compute the bond-break score and the number of
   broken bonds;
4. keep it only if `bondbreaks <= max_broken_bonds` and
   `score < missingfragmentpenalty + 5`.

Then apply up to `max_water_losses` terminal `-OH` / `-NH2` losses.

This is a heuristic: it does not enumerate every subset of broken bonds.
Validated against brute-force bond cutting, it misses some multi-bond-cut
substructures (caffeine B=3: 175 vs 183; quercetin B=3: 369 vs 428). That is
original MAGMa behavior.

### 3.2 Bond-break score

For every bond crossing the fragment boundary:

```text
score += BOND_TYPE_WEIGHTS[bond] * HETERO_BOND_WEIGHTS
SINGLE = 1, DOUBLE = 2, TRIPLE = 3, AROMATIC = 3
C-C bond: x2
bond involving a heteroatom: x1
missingfragmentpenalty = 10
```

Aromatic bonds are **not forbidden**, only penalized (3 each). This is the main
difference from MS-DIAL, which does not cleave aromatic bonds.

### 3.3 Ion m/z / H-shift variants

For a fragment with `b` broken bonds, MAGMa stores masses:

```text
fragment_mass + k * H_MASS
k = -b + ionmode, ..., b + ionmode        (b > 0)
H_MASS = 1.0078250321
```

and an exact-mass cell at `k = 0`. The ion m/z is:

```text
m/z = stored_mass - ionmode * ELECTRON_MASS
ELECTRON_MASS = 0.0005486
```

`ionmode = +1` (positive) or `-1` (negative). Charge is fixed at 1.

**Intact-fragment quirk (`b = 0`):** `add_fragment` keeps both the exact mass
(`k = 0`) and the general `k = ionmode` cell. Therefore the intact fragment is
stored as:

- `k = 0` -> `M - e-` (neutral radical ion mass);
- `k = +1` positive / `k = -1` negative -> `[M+H]+` / `[M-H]-`.

`find_fragments` sees both, so MAGMa can match a precursor ion if it appears in
the peak list. `predict_ions` excludes `b = 0` by default; use
`include_intact=True` to keep both variants.

**Impossible H shifts:** MAGMa can store a negative `k` larger than the
fragment's H count (e.g. `HO` with `k = -2`). The mass is defined, the label is
`[X-2H]`, but no formula with negative H exists. In the package `ion_formula`
is empty for those; `neutral_formula`, `delta_h` and `ion_label` remain valid.
Use `valid_h_only=True` to drop them.

### 3.4 Matching

For a peak m/z, MAGMa matches stored masses within:

```text
max(mass * precision, mass + abs_da)
vs
min(mass / precision, mass - abs_da)
```

The Python API uses the equivalent symmetric window
`max(ppm * mz / 1e6, abs_da)` with `mass = mz + ionmode * ELECTRON_MASS`.

MAGMa default: 5 ppm + 1 mDa. For comparison with MS-DIAL/MetFrag (0.01 Da),
use 10 ppm + 10 mDa.

Per peak, the best candidate is chosen by:

1. lowest bond-break score,
2. smallest `|delta_h|`,
3. smallest absolute ppm error,
4. larger fragment.

This mirrors the preference order in `gethit()`.

## 4. How to apply it

### 4.1 Structure-only predicted ions

```python
import sys
sys.path.insert(0, r"D:\MSMine\scripts")
from magma_frag import predict_ions

ions = predict_ions("CC(=O)Oc1ccccc1C(=O)O",   # aspirin
                    ionmode=1,
                    max_broken_bonds=3,
                    max_water_losses=1,
                    max_ions=100)
for ion in ions[:10]:
    print(ion.mz, ion.ion_formula, ion.ion_label,
          ion.delta_h, ion.score, ion.bondbreaks, ion.fragment_smiles)
```

- `max_ions=None` returns the full enumeration (can be millions for large
  molecules).
- `valid_h_only=True` removes impossible negative H shifts.
- `include_intact=True` adds the intact `M` and `[M+H]+`/`[M-H]-` variants.

### 4.2 Match a peak list

```python
from magma_frag import assign_spectrum, coverage_summary

res = assign_spectrum(
    "CC(=O)Oc1ccccc1C(=O)O",
    peaks_mz=[181.0495, 163.0390, 121.0284, 105.0335],
    peaks_intensity=[20, 5, 100, 60],
    ionmode=1,
    ppm=5.0, abs_da=0.001,
    max_broken_bonds=3, max_water_losses=1,
    main_indices=[2],          # optional: main peaks
)
print(res.coverage, res.intensity_coverage, res.main_coverage)
for p in res.peaks:
    print(p.peak_mz, p.matched, p.pred_mz, p.ppm,
          p.ion_label, p.neutral_formula, p.ion_formula, p.score)
print(coverage_summary(res))
```

### 4.3 Low-level engine

```python
from magma_frag import FragmentEngine, smiles_to_molblock

mb = smiles_to_molblock("CN1C=NC2=C1C(=O)N(C(=O)N2C)C")  # caffeine
eng = FragmentEngine(mb, max_broken_bonds=3, max_water_losses=1,
                     ionisation_mode=1, skip_fragmentation=False, molcharge=0)
n = eng.generate_fragments()
hits = eng.find_fragments(mass=195.0877, parent=0, precision=1 + 5e-6,
                          mz_precision_abs=0.001)
# hits: [mask, score, bondbreaks, base_mass, deltaH]
```

## 7. Pitfalls

1. **Coverage is not precision.** The full enumeration explains many peaks
   because it generates many ions; `score=10` assignments usually mean three
   aromatic bond cuts and are energetically unfavorable.
2. **Aromatic bonds are cleaved.** Unlike MS-DIAL; this is why MAGMa covers
   quinoline/indole/naphthalene fragments.
3. **Wide H shifts.** Positive-mode `b=3` fragments can carry up to `+4 H`;
   MetFrag caps at ±2. This explains large-molecule coverage but also
   chemically odd ions.
4. **b=0 has two variants.** A precursor ion peak can be matched by the intact
   `[M+H]+`/`[M-H]-` cell. Do not count a precursor peak as a fragment peak
   without saying so.
5. **Impossible negative H shifts exist.** `HO` with `k=-2` is stored; use
   `valid_h_only=True` if you need formula-valid ions.
6. **Charge 1 only.** No `[M+2H]2+`, no multi-charge fragments.
7. **Only `[M+H]+` / `[M-H]-`.** Na/NH4/Cl-specific fragment chemistry is not
   modeled.
8. **No intensity model.** MAGMa ranks by bond-break score, not by expected
   intensity.
9. **Consensus spectra merge collision energies.** A single in-silico model
   cannot explain every peak.
10. **MAGMa+ dynamic weights are not applied by default.** The package uses
    the original MAGMa weights and `missingfragmentpenalty=10`. MAGMa+
    reweights DOUBLE/AROMATIC and tunes the penalty per polarity/class
    (`MAGMa_plus.py:142-176`); that requires the candidate-ranking classifier.
11. **Formula notation.** `engine.get_fragment_info()` keeps MAGMa's element
    order (H first); `PredictedIon` / `MatchedPeak` use Hill notation. The
    element counts and masses are the same.

## 9. Honesty rules

- Never call coverage a probability or a precision.
- Always state `max_broken_bonds`, `max_water_losses`, polarity, and the mass
  window.
- Say "outside MAGMa's fragment space" (max 3 cuts, H-shift range, charge 1)
  when a peak is unmatched, not "not a real fragment".
- Do not claim chemical validity for `score=10` / multi-aromatic-cut / large
  ΔH assignments without an independent argument.
- Quote the over-generation control when comparing MAGMa with other
  fragmenters.
