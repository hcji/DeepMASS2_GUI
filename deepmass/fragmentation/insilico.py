# -*- coding: utf-8 -*-
"""Small, dependency-free in-silico plausibility rules for fragment ions.

The two rules are ports of the documented MSMine references:

* MetFrag bond-dissociation energies (``BondEnergies.java``) used to score the
  bonds broken on the path from the precursor to a fragment;
* MS-DIAL's even-electron / hydrogen-rearrangement likelihood
  (``SpectralAssigner.cs``) used to judge the hydrogen shift of an ion.

They are deterministic heuristics, not probabilities.  The mechanism score
uses them only to weight predicted fragments before matching, and records the
resulting soft score so every ranking change stays auditable.
"""
from __future__ import annotations

import math

# MetFragLib/.../additionals/BondEnergies.java (kJ/mol), ported from
# D:\MSMine\scripts\metfrag_insilico\port.py.
DEFAULT_BOND_ENERGY = 348.0
BDE_TABLE: dict[tuple[str, str, str], float] = {
    ("H", "H", "-"): 431.0, ("H", "C", "-"): 412.0, ("H", "Si", "-"): 318.0,
    ("H", "N", "-"): 388.0, ("H", "P", "-"): 322.0, ("H", "O", "-"): 463.0,
    ("H", "S", "-"): 338.0, ("H", "F", "-"): 562.0, ("H", "Cl", "-"): 431.0,
    ("H", "Br", "-"): 366.0, ("H", "I", "-"): 299.0, ("H", "B", "-"): 389.0,
    ("C", "C", "-"): 348.0, ("C", "C", "="): 612.0, ("C", "C", "~"): 837.0,
    ("C", "O", "-"): 360.0, ("C", "O", "="): 743.0,
    ("C", "N", "-"): 305.0, ("C", "N", "="): 613.0, ("C", "N", "~"): 890.0,
    ("C", "F", "-"): 484.0, ("C", "Cl", "-"): 338.0, ("C", "Br", "-"): 276.0,
    ("C", "I", "-"): 238.0, ("C", "S", "-"): 272.0, ("C", "S", "="): 573.0,
    ("C", "Si", "-"): 318.0, ("C", "P", "-"): 264.0, ("C", "B", "-"): 356.0,
    ("P", "P", "-"): 201.0, ("P", "O", "-"): 335.0, ("P", "O", "="): 544.0,
    ("P", "S", "="): 335.0, ("P", "F", "-"): 490.0, ("P", "Cl", "-"): 326.0,
    ("P", "Br", "-"): 264.0, ("P", "I", "-"): 184.0,
    ("F", "Cl", "-"): 313.0, ("Si", "Si", "-"): 176.0,
    ("N", "N", "-"): 163.0, ("N", "N", "="): 409.0, ("N", "N", "~"): 944.0,
    ("O", "O", "-"): 146.0, ("O", "O", "="): 496.0,
    ("F", "F", "-"): 158.0, ("Cl", "Cl", "-"): 242.0,
    ("Br", "Br", "-"): 193.0, ("I", "I", "-"): 151.0,
    ("S", "Cl", "-"): 255.0, ("S", "S", "="): 425.0, ("S", "O", "="): 522.0,
    ("N", "O", "="): 607.0, ("N", "O", "-"): 222.0, ("S", "S", "-"): 226.0,
    ("F", "N", "-"): 272.0, ("F", "O", "-"): 184.0, ("F", "S", "-"): 226.0,
}


def bond_type_char(order: float, aromatic: bool) -> str:
    """MetFrag's bond-type key: aromatic bonds use the C=C entry."""
    if aromatic:
        return "="
    if order >= 3.0:
        return "~"
    if order >= 2.0:
        return "="
    return "-"


def bde_lookup(symbol_a: str, symbol_b: str, order: float, aromatic: bool) -> float:
    """Bond-dissociation energy in kJ/mol for one cleaved bond."""
    kind = bond_type_char(order, aromatic)
    value = BDE_TABLE.get((symbol_a, symbol_b, kind))
    if value is None:
        value = BDE_TABLE.get((symbol_b, symbol_a, kind))
    return float(DEFAULT_BOND_ENERGY if value is None else value)


VALID_CNOPS = {"C", "N", "O", "P", "S"}


def fragment_plausibility(frag: dict) -> float:
    """Deterministic 0-1 plausibility of one predicted fragment ion.

    Combines the three documented in-silico views:

    * MAGMa's bond-break score (aromatic/CC bonds cost more);
    * MetFrag's summed BDE of the broken bonds, relative to a typical
      350 kJ/mol per cut;
    * MS-DIAL's HR/EE likelihood (softened so radical ions are not crushed).

    The value is used as a soft predicted intensity.  It is a heuristic, not a
    calibrated probability; the audit columns keep the raw terms visible.
    """
    n_cuts = max(1.0, float(frag.get("n_cuts", 1) or 1))
    magma = float(frag.get("cut_magma_score", 0.0) or 0.0)
    bde = float(frag.get("cut_bde_energy", 0.0) or 0.0)
    variant = abs(float(frag.get("variant", 0.0) or 0.0))
    score = math.exp(-0.08 * magma)
    score *= math.exp(-0.0015 * max(0.0, bde - 350.0 * n_cuts))
    score *= 0.90 ** max(0.0, n_cuts - 1.0)
    if variant > 2.0:
        score *= 0.80 ** (variant - 2.0)
    # MS-DIAL HR/EE values are 1.0 / 0.7 / 0.2.  Soften the 0.2 branch:
    # MetFrag reports radical ions as common, so a parity violation is a
    # penalty rather than an exclusion.
    hr = frag.get("hr_likelihood")
    if hr is not None and frag.get("hr_avail"):
        score *= 0.4 + 0.6 * float(hr)
    if frag.get("charge_retention") is not None and not frag.get("charge_retention"):
        score *= 0.85
    if frag.get("is_common_loss"):
        score *= 1.10
    return min(1.0, max(0.01, score))


def hydrogen_rearrangement_penalty(
    h_shift: int,
    cut_elements: tuple[str, ...] | list[str],
    polarity: str,
    is_solvent_adduct: bool = False,
) -> tuple[float, bool, bool]:
    """MS-DIAL HR/EE rule.

    ``h_shift`` is the C# loop variable ``i`` (positive = fewer H than the
    hydrogen-saturated neutral fragment).  Returns ``(likelihood, is_ee,
    is_hr)``; the likelihood is 1.0 (allowed), 0.7 (HR-only) or 0.2
    (parity/even-electron violation).  It is a soft penalty, not a filter.
    """
    ee = 1.0
    hr = 1.0
    if is_solvent_adduct:
        return (0.2, False, False) if h_shift % 2 else (1.0, True, True)
    if h_shift % 2 == 0:
        ee = 0.2
    s_count = sum(1 for e in cut_elements if e == "S")
    if (polarity != "negative" or s_count == 0) and h_shift % 2 == 0:
        hr = 0.2
    c_count = sum(1 for e in cut_elements if e == "C")
    p_count = sum(1 for e in cut_elements if e == "P")
    n_count = sum(1 for e in cut_elements if e == "N")
    o_count = sum(1 for e in cut_elements if e == "O")
    if c_count + p_count + n_count + o_count + s_count == len(cut_elements):
        expected = -2 * (c_count + p_count) + (1 if polarity != "negative" else -1)
        matched = False
        if polarity == "negative":
            if h_shift in (expected - 2 * s_count - 1, expected - 2 * s_count):
                matched = True
        else:
            # MS-DIAL's positive-mode sulfur loop is dead code when s_count=0;
            # reproduce it so the rule matches the original.
            for _ in range(s_count):
                if h_shift in (expected, expected - 2 * s_count):
                    matched = True
                    break
        if not matched and hr == 1.0:
            hr = 0.7
    return max(ee, hr), ee > 0.5, hr > 0.5
