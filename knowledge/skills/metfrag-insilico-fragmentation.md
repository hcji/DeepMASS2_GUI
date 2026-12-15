---
name: metfrag-insilico-fragmentation
description: Predict and explain in-silico MS/MS fragmentation with MetFrag / MetFragRelaunched, or reproduce MetFrag's top-down fragmenter and peak matching. Use when asked about MetFrag, in-silico fragmentation, in silico 碎片预测, MetFragRelaunched, TopDownFragmenter, NewFragmenterScore, MetFrag fragment ions or neutral losses, adduct/radical ion matching, hydrogen shifts in MetFrag, or how MetFrag differs from MS-DIAL / MS-FINDER fragmentation. Triggers include MetFrag, in-silico fragmentation, in silico 碎片, 理论碎片, 碎片预测, TopDownFragmenter, NewFragmenterScore, MetFrag matchToPeak, adduct ion, radical ion, BDE energy, and comparisons of MetFrag vs MS-DIAL.
---

# MetFrag In-Silico Fragmentation

## 1. What this skill is for

Predict and explain the fragment ions that MetFrag / MetFragRelaunched derives
from a structure, and match them to an observed MS/MS peak list.

Use it for:
- "What fragments does MetFrag predict for this SMILES?"
- "Which MetFrag fragment/H shift explains this peak?"
- reproducing MetFrag's top-down fragmenter;
- comparing MetFrag and MS-DIAL / MS-FINDER fragmentation behaviour;
- explaining why MetFrag matches an ion as a radical or as an adduct ion.

Do not use it for intensity prediction (MetFrag scores matches, it does not
model peak intensity) or for de novo reaction mechanisms beyond bond cleavage.

## 3. The algorithm in eight lines

1. Start from the intact structure; cut heavy-atom bonds in increasing index
   order.
2. A cut that splits the graph gives two **valid** fragments.
3. A cut that does not split is a ring opening; cut later ring bonds until the
   graph splits. One-piece intermediates are **not matched**.
4. Fragment mass = Σ(atom exact mass + original H count × H mass). **No H is
   added at the cut** — fragments are radicals.
5. For each valid fragment, test the precursor-adduct ion and the radical ion.
6. For each ion, test H shifts `0, ±1, …, ±tree_depth` (default depth 2).
7. For each peak choose the match with the lowest
   `ΣBDE(broken bonds) + 100 × |H shift|`.
8. Defaults: `MaximumTreeDepth=2`, 10 ppm + 0.01 Da.

Ion corrections (Constants.getIonisationTypeMassCorrection):

```text
[M+H]+: adduct mass = H_mass - electron = proton
[M-H]-: adduct mass = -H_mass + electron = -proton
[M]   : radical correction = -electron (positive) / +electron (negative)
```

For `[M-H]-`, one H is subtracted from the available H count when checking
H-loss shifts (`substractHydrogenFromCharge=1`).

## 4. Usage

```python
import sys
sys.path.insert(0, r"D:\MSMine\scripts")
from metfrag_insilico import annotate, backends, predict_ions

backends()   # {'java': True, 'python': True}

peaks_mz = [117.0573, 128.0495, 145.0528]
peaks_intensity = [100.0, 20.0, 10.0]

res = annotate("Oc1ccc2ncccc2c1", "[M+H]+", peaks_mz, peaks_intensity,
               max_depth=2, backend="auto")
res["backend"]       # 'java' when available
res["fragments"]     # unique valid fragments
res["matches"]       # all (fragment, peak, H shift, ion type) matches
for peak_idx, m in sorted(res["best"].items()):
    print(peaks_mz[peak_idx], m["fragment_formula"], m["h_shift"],
          m["ion_type"], m["energy"])
```

`best` fields: `depth`, `fragment_mass`, `fragment_formula`, `n_broken`,
`peak_index`, `peak_mz`, `h_shift`, `ion_type` (`adduct`/`radical`),
`matched_mz`, `energy`.

Structure-only candidates (Python backend):

```python
ions = predict_ions("CCO", "[M+H]+", top_n=100, include_precursor=False)
# mz, ion_formula, h_shift, ion_type, tree_depth, n_broken, bde, energy
```

To force the Python port: `backend="python"`. To require exactness:
`backend="java"` (raises if the JDK/jar is missing).

## 5. The pitfalls that matter

1. **No hydrogen capping.** Unlike MS-DIAL/MS-FINDER, MetFrag does not add H at
   the cut. A one-bond fragment is a radical; the ion is formed by adding the
   adduct correction and then ±H. Do not describe MetFrag fragments as
   "saturated".
2. **Radical ions are first-class.** In the 500-compound NIST26-HR test, 55%
   of matched peaks were radical ions, 45% adduct ions. Never assume every
   MetFrag match is even-electron.
3. **H shift is bounded by tree depth.** With the default depth 2, only
   `0, ±1, ±2` are possible. MS-DIAL allows up to `±2 × number of cuts`
   (e.g. ±6). This is why MetFrag misses peaks that MS-DIAL explains with
   `ΔH = −4…−6`.
4. **Aromatic rings are cleaved.** MetFrag's `traverseMolecule` has no aromatic
   bond exclusion; benzene/naphthalene/quinoline ring fragments are allowed.
   MS-DIAL skips aromatic bonds, so this is MetFrag's main advantage on
   aromatic compounds.
5. **Only valid (split) fragments are matched.** Root and one-piece ring
   intermediates are not matched. Do not call an unmatched ring intermediate a
   "MetFrag prediction".
6. **The score is an energy, not a probability.** `energy = ΣBDE + 100|ΔH|`;
   lower is better. The final MetFrag score also uses peak m/z and intensity
   through α/β/γ, but best-fragment selection uses only energy.
7. **Tolerance is 10 ppm + 0.01 Da by default.** State the tolerance and the
   adduct; an m/z is meaningless without them.
8. **Depth 2 is the default.** Increasing depth changes both the fragment set
   and the allowed H shifts.

## 9. Honesty rules

- Say which backend produced the result (`java` or `python`).
- Never present an energy as a probability; it is a heuristic score.
- Never claim an ion is even-electron without checking `ion_type` and the H
  shift.
- If a peak is unmatched, say it is outside the generated fragment set; do not
  invent a fragment.
- For ring-rich molecules with the Python backend, state that the fragment list
  is a superset and may contain extra depth-2 ring fragments.
