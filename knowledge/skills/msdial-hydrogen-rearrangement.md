---
name: msdial-hydrogen-rearrangement
description: Reproduce, explain, or apply MS-DIAL / MS-FINDER hydrogen-rearrangement (HR) and even-electron (EE) rules to MS/MS fragment ions. Use when asked about 氢重排 / 氢迁移 / 氢原子重排 / 氢重排规则, hydrogen rearrangement, H shift, HR rule, even-electron rule, why a fragment has a given hydrogen count, what the rearranged-hydrogen number means, or how MS-DIAL's FragmentPeakMatcher / SpectralAssigner scores a fragment. Also use when porting, validating, or debugging the MS-DIAL structure fragmenter and its HR likelihood. Triggers include 氢重排, 氢迁移, 氢原子重排, 重排氢, hydrogen rearrangement, HR rule, even electron rule, even-electron, H shift, rearranged hydrogen, HrLikelihood, isHrRule, FragmentPeakMatcher, SpectralAssigner, getFragmentLikelihood.
---

# MS-DIAL Hydrogen-Rearrangement Rules

## 1. What this skill is for

Explain or reproduce the HR/EE rule used by MS-DIAL and MS-FINDER when a
structure-derived fragment is matched to an observed MS/MS peak.

The rule answers one question:

> Given a hydrogen-saturated neutral fragment and an observed ion at m/z, how
> many hydrogens were gained or lost, and does that H shift satisfy the
> even-electron and hydrogen-rearrangement expectations?

It is a **soft scoring rule**, not a filter: a violating ion still gets a
likelihood (0.2 or 0.7) and can still be assigned if the other four terms
(Ma, Bc, Fl, Be) are strong.

Use it for:
- interpreting `RearrangedHydrogen` / `HrLikelihood` / `isHrRule` in MS-DIAL
  and MS-FINDER outputs;
- reproducing MS-DIAL fragment assignment for a SMILES + peak list;
- checking whether an observed ion is parity-allowed;
- teaching/debugging the rule or porting it to another language.

Do not use it for:
- predicting fragment intensities (MS-DIAL does not model intensity);
- aromatic-ring fragmentation (the generator does not cleave aromatic bonds);
- adducts other than `[M+H]+` / `[M-H]-` unless you explicitly pass a
  solvent-adduct mass and use the inverted-parity branch.

## 3. The rule, exactly

### 3.1 H shift

MS-DIAL builds a **hydrogen-saturated neutral fragment** with exact mass
`F`. An observed ion is matched by enumerating an integer `i`:

```text
m/z = F - i * HYDROGEN_MASS - electron
HYDROGEN_MASS = 1.007825035
ELECTRON_MASS = 0.0005485799
electron = +ELECTRON_MASS (positive), -ELECTRON_MASS (negative)
```

- `i > 0`: the ion has **fewer** H than the saturated fragment.
- `i < 0`: the ion has **more** H.
- The value stored in MS-DIAL is `RearrangedHydrogen = -i`.
- Enumeration range: positive `i = -1 .. 2*n_cut`; negative
  `i = 0 .. 2*n_cut + 2`, where `n_cut` is the number of cleaved bonds
  bounding the fragment. The first `i` inside the mass tolerance wins; it is
  not optimized.

### 3.2 Penalties

Let `cut_elements` be the element symbols of the cleaved atoms on the
fragment side (C# `CleavedAtomDictionary`), and `S` the number of cleaved
sulfur atoms.

```text
EE penalty = 0.2 if i is even else 1.0
HR penalty = 0.2 if i is even and (polarity != negative or S == 0)

expected = -2*(C + P) + 1   (positive)
         = -2*(C + P) - 1   (negative)

negative: matched if i == expected - 2*S - 1
                 or i == expected - 2*S
positive: matched if i == expected
                 or i == expected - 2*S      # only evaluated inside range(S)

if not matched and HR penalty == 1.0: HR penalty = 0.7

HrLikelihood = max(EE penalty, HR penalty)
is_ee = EE penalty > 0.5
is_hr = HR penalty > 0.5
```

Only fragments whose cut atoms are all in `{C, N, O, P, S}` are evaluated;
if a halogen or other element is among the cut atoms, the expectation block is
skipped and only the parity penalty applies.

### 3.3 Solvent adducts

For `[M+Na]+`, `[M+NH4]+`, `[M+HCOO]-`, etc. MS-DIAL uses the inverse parity:

```text
odd  i -> HrLikelihood = 0.2, is_ee = False, is_hr = False
even i -> HrLikelihood = 1.0, is_ee = True,  is_hr = True
```

The Python API exposes this as
`hydrogen_rearrangement_penalty(..., is_solvent_adduct=True)` and
`assign_spectrum(..., solvent_adduct=<mass>)`. The mass convention is the C#
one:

```text
solvent_adduct = adduct_exact_mass - ELECTRON_MASS   (positive)
               = adduct_exact_mass + ELECTRON_MASS   (negative)
```

For `[M+H]+`/`[M-H]-` the value is below 1.1 and is treated as 0.

## 4. The pitfall that matters most

`HrLikelihood = max(EE, HR)`, and **the positive-mode S=0 expectation check is
dead code**:

```csharp
for (int i = 0; i < sCount; i++)   // sCount == 0 -> body never runs
```

Consequences (confirmed on 500 NIST26-HR consensus spectra):

- Positive mode without sulfur: odd `i` has EE = 1.0, which masks HR = 0.7
  (or 1.0); even `i` has both EE and HR = 0.2. Therefore
  `HrLikelihood ∈ {1.0, 0.2}` and `is_hr == is_ee`. The C/N/O/P expectation
  never changes the result.
- The 0.7 HR-only value appears almost exclusively for **negative-mode even
  `i` with cleaved sulfur** (EE = 0.2, HR = 0.7 or 1.0).
- Do not describe the rule as "checks the expected hydrogen count" in
  positive mode. It effectively checks parity.

Observed distribution in the 500-compound run:
`HrLikelihood = 1.0` 74.1%, `0.2` 25.7%, `0.7` 0.2%.

## 5. How to apply it

### 5.1 Pure rule check

```python
import sys
sys.path.insert(0, r"D:\MSMine\scripts")
from msdial_hr import hydrogen_rearrangement_penalty

# positive, one C cleaved, i=1 -> parity passes; HR is masked by EE
likelihood, is_ee, is_hr = hydrogen_rearrangement_penalty(1, ("C",), "positive")
# (1.0, True, True)

# negative, one C cleaved, i=2 -> even, no S -> 0.2
hydrogen_rearrangement_penalty(2, ("C",), "negative")
# (0.2, False, False)
```

### 5.2 Full structure -> fragments -> assignment

```python
import numpy as np
from msdial_hr import MSDialStructure, assign_spectrum

struct = MSDialStructure("CC(=O)Oc1ccccc1C(=O)O")  # aspirin
frags = struct.fragments(mass_min=50.0)             # TreeDepth=2

ions = assign_spectrum(
    struct, frags,
    peaks_mz=np.array([181.0495, 163.0390, 121.0284, 105.0335]),
    peaks_intensity=np.array([20.0, 5.0, 100.0, 60.0]),
    polarity="positive",
    tol_da=0.01,
)
for ion in ions:
    print(ion.peak_mz, struct.fragment_formula(ion.frag),
          ion.rearranged_h, ion.hr, ion.is_ee, ion.is_hr)
```

### 5.3 Structure-only candidate ions

```python
from msdial_hr import predict_ions
candidates = predict_ions(struct, frags, "positive", top_n=100)
# each PredictedIon: mz, formula, h_shift, rearranged_h, tree_depth, hr, is_ee, is_hr
```

## 6. How to explain an assignment to a user

Report these fields, not just "it matches":

1. observed m/z and the saturated neutral fragment mass `F`;
2. `i` and `RearrangedHydrogen = -i`;
3. fragment formula/SMILES and `tree_depth` / `n_cut`;
4. `HrLikelihood`, `is_ee`, `is_hr`;
5. the other four terms if relevant: `Ma` (mass error), `Bc` (bond cleavage),
   `Fl` (parent linkage), `Be` (BDE);
6. the caveat that the rule is a soft penalty and that positive-mode HR is
   effectively parity-only.

Do not say "the HR rule confirms this ion" when `HrLikelihood` is 0.2. Say
"the ion violates the even-electron parity rule; MS-DIAL still accepts it
because the total likelihood is dominated by the other terms."

## 7. Fragment generation assumptions that bound the rule

The rule can only evaluate fragments the generator produces:

- `TreeDepth = 2`: single and double bond cleavages, plus one optional
  third "frequently splitable" bond (-OH, -COOH, -NH2, PO3).
- **Aromatic ring bonds are not cleaved** (except heteroaromatic rings and a
  benzene/ketone single-bond exception). Benzene, naphthalene, quinoline and
  indole ring fragments therefore cannot be assigned.
- Ring bonds require a second bond in the same ring (ring opening).
- P/S atoms with a remaining valence of 3/5 or 2/4/6 do not receive H at the
  cut.
- The matcher is greedy and soft; the same fragment may be assigned to several
  peaks.

Validation on 500 NIST26-HR consensus spectra: mean peak coverage **0.594**
(median 0.606), intensity-weighted mean 0.740, main-peak mean 0.694; aromatic
compounds are the main failure mode. Full report:
`D:\MSMine_log\frag_pred\out\msdial_report.md`.

### Verified against the original C#

With .NET SDK 8.0.428 installed at `D:\MSMine_log\tools\dotnet`, the original
`CommonStandard` was built (net8.0) and called through
`verify/MsdialVerify` (`MoleculeConverter.SmilesToStructure`,
`FragmentGenerator.GetFragmentCandidates`,
`FragmentPeakMatcher.GetSpectralAssignmentResult`).

| compound | C# fragments | Python fragments | C# matches | Python matches |
|---|---:|---:|---:|---:|
| XCRPPAPDRUBKRJ (quinolin-7-ol) | 2 | 2 | 4 | 4 |
| KUIKAQQHWIBPIM (naphthalenone) | 274 | 274 | 51 | 51 |
| PYBFOSCCWZPUSC (ester) | 75 | 75 | 10 | 10 |

All fragments (formula + tree depth + cleaved-bond count + mass) and all
assignments (peak + rearranged H + tree depth + formula) match. Maximum
likelihood difference is `Total < 4e-4`, residual `MaLikelihood` from CDK's
`float` atom masses vs Python `double`.

Verification exposed one bug, now fixed: C# marks a **singly bonded O⁻**
(nitro/carboxylate) as `O_Hydroxy`, so its N–O/C–O bond is a frequent third cut;
the Python port originally only counted O–H. After the fix the ester matches
exactly. Details: `D:\MSMine_log\MsdialWorkbench\verify\VERIFICATION.md`.

## 9. Honesty rules

- Never quote `HrLikelihood` as a probability or a confidence score; it is a
  heuristic factor in a sum.
- Never claim the HR rule validates an ion whose `is_hr` is false / whose
  `HrLikelihood` is 0.2.
- State the polarity, adduct, `TreeDepth`, and mass tolerance used.
- If a fragment cannot be generated (aromatic ring, >2 cleavages), say it is
  outside the MS-DIAL model rather than "not a real fragment".
