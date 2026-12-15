# -*- coding: utf-8 -*-
"""Pure-Python formula mass and isotope-pattern helpers.

The tables below are the CDK 2.2 major-isotope masses and natural abundances
for the elements common in metabolite formulas.  The isotope-pattern
convolution and the similarity score follow CDK's IsotopePatternGenerator /
IsotopePatternSimilarity algorithms, without a JVM.
"""
from __future__ import annotations

import bisect
import re

import numpy as np
from rdkit import Chem

FORMULA_RE = re.compile(r"([A-Z][a-z]?)(\d*)")

# CDK major isotope exact masses (float values as returned by CDK 2.2).
MAJOR_MASS = {
    "C": 12.0, "H": 1.007825032, "N": 14.003074, "O": 15.99491462,
    "S": 31.972071, "P": 30.97376163, "F": 18.99840322,
    "Cl": 34.96885268, "Br": 78.9183371, "I": 126.904473,
    "Si": 27.97692653, "Na": 22.98976928, "K": 38.96370668,
    "B": 11.0093054, "Se": 79.9165213, "As": 74.9215965,
    "Fe": 55.9349375, "Cu": 62.9295975, "Zn": 63.9291422,
    "Mg": 23.9850417, "Ca": 39.96259098,
}

# (exact mass, natural abundance in percent), abundance > 0 only.
ISOTOPES = {
    "C": [(12.0, 98.93), (13.00335484, 1.07)],
    "H": [(1.007825032, 99.9885), (2.014101778, 0.0115)],
    "N": [(14.003074, 99.636), (15.0001089, 0.364)],
    "O": [(15.99491462, 99.757), (16.9991317, 0.038), (17.999161, 0.205)],
    "S": [(31.972071, 94.93), (32.97145876, 0.76),
          (33.9678669, 4.29), (35.96708076, 0.02)],
    "P": [(30.97376163, 100.0)],
    "F": [(18.99840322, 100.0)],
    "Cl": [(34.96885268, 75.76), (36.96590259, 24.24)],
    "Br": [(78.9183371, 50.69), (80.9162906, 49.31)],
    "I": [(126.904473, 100.0)],
    "Si": [(27.97692653, 92.2297), (28.9764947, 4.6832),
           (29.97377017, 3.0872)],
    "Na": [(22.98976928, 100.0)],
    "K": [(38.96370668, 93.2581), (39.96399848, 0.0117),
          (40.96182576, 6.7302)],
    "B": [(10.012937, 19.9), (11.0093054, 80.1)],
    "Se": [(73.9224764, 0.89), (75.9192136, 9.37), (76.919914, 7.63),
           (77.9173091, 23.77), (79.9165213, 49.61), (81.9166994, 8.73)],
    "As": [(74.9215965, 100.0)],
    "Fe": [(53.9396105, 5.845), (55.9349375, 91.754),
           (56.935394, 2.119), (57.9332756, 0.282)],
    "Cu": [(62.9295975, 69.17), (64.9277895, 30.83)],
    "Zn": [(63.9291422, 48.63), (65.9260334, 27.9),
           (66.9271273, 4.1), (67.9248442, 18.75), (69.9253193, 0.62)],
    "Mg": [(23.9850417, 78.99), (24.98583692, 10.0), (25.98259293, 11.01)],
    "Ca": [(39.96259098, 96.941), (41.95861801, 0.647),
           (42.9587666, 0.135), (43.9554818, 2.086),
           (45.9536926, 0.004), (47.952534, 0.187)],
}

_TOL = 0.00005
_MIN_ABUNDANCE = 1e-10


def parse_formula(formula: str) -> dict[str, int]:
    counts: dict[str, int] = {}
    for element, number in FORMULA_RE.findall(str(formula or "")):
        if element:
            counts[element] = counts.get(element, 0) + (int(number) if number else 1)
    return counts


def _major_mass(symbol: str) -> float:
    if symbol in MAJOR_MASS:
        return MAJOR_MASS[symbol]
    pt = Chem.GetPeriodicTable()
    z = pt.GetAtomicNumber(symbol)
    return float(pt.GetMassForIsotope(z, pt.GetMostCommonIsotope(z)))


def formula_exact_mass(formula: str) -> float:
    """Sum major-isotope masses in atomic-number order (CDK-compatible)."""
    pt = Chem.GetPeriodicTable()
    items = []
    for element, count in parse_formula(formula).items():
        try:
            z = pt.GetAtomicNumber(element)
        except Exception:
            continue
        items.append((z, _major_mass(element), count))
    items.sort(key=lambda item: item[0])
    total = 0.0
    for _z, mass, count in items:
        total += mass * count
    return total


def _element_isotopes(symbol: str) -> list[tuple[float, float]]:
    if symbol in ISOTOPES:
        return ISOTOPES[symbol]
    pt = Chem.GetPeriodicTable()
    z = pt.GetAtomicNumber(symbol)
    out = []
    for a in range(1, 300):
        try:
            abundance = pt.GetAbundanceForIsotope(z, a)
            mass = pt.GetMassForIsotope(z, a)
        except Exception:
            continue
        if abundance and abundance > 0:
            out.append((float(mass), float(abundance)))
    return out


def _merge(pattern: list[tuple[float, float]]) -> list[tuple[float, float]]:
    """Merge masses within CDK's 5e-5 tolerance and drop negligible peaks."""
    if not pattern:
        return []
    pattern.sort(key=lambda item: item[0])
    merged = []
    for mass, abundance in pattern:
        if merged and abs(mass - merged[-1][0]) <= _TOL:
            merged[-1] = (merged[-1][0], merged[-1][1] + abundance)
        else:
            merged.append((mass, abundance))
    return [(m, a) for m, a in merged if a > _MIN_ABUNDANCE]


def isotope_pattern(formula: str, min_intensity: float = 0.001):
    """Return ``(mass, intensity)`` pairs following CDK's generator."""
    pattern: list[tuple[float, float]] = []
    first = True
    for element, count in parse_formula(formula).items():
        isotopes = _element_isotopes(element)
        if not isotopes:
            continue
        for _ in range(count):
            if first:
                pattern = list(isotopes)
                first = False
            else:
                new = []
                for m1, a1 in pattern:
                    if a1 <= 0:
                        continue
                    for m2, a2 in isotopes:
                        if a2 <= 0:
                            continue
                        new.append((m1 + m2, a1 * a2 * 0.01))
                pattern = _merge(new)
    if not pattern:
        return np.empty((0, 2))
    pattern = _merge(pattern)
    biggest = max(a for _m, a in pattern) or 1.0
    pattern = [(m, a / biggest) for m, a in pattern]
    # CDK always keeps the most intense peak; others must pass minIntensity.
    top = max(pattern, key=lambda item: item[1])
    kept = [top] + [p for p in pattern if p is not top and p[1] >= min_intensity]
    kept.sort(key=lambda item: item[0])
    return np.asarray(kept, dtype=float)


def _normalized_sorted(pattern) -> list[tuple[float, float]]:
    arr = np.asarray(pattern, dtype=float)
    if arr.ndim != 2 or len(arr) == 0:
        return []
    order = np.argsort(-arr[:, 1], kind="mergesort")
    values = [(float(arr[i, 0]), float(arr[i, 1])) for i in order]
    biggest = max(a for _m, a in values) or 1.0
    return [(m, a / biggest) for m, a in values]


def isotope_similarity(pattern_1, pattern_2, tolerance_ppm: float = 10) -> float:
    """CDK's IsotopePatternSimilarity.compare, including its tolerance rule."""
    iso1 = _normalized_sorted(pattern_1)
    iso2 = _normalized_sorted(pattern_2)
    if not iso1 or not iso2:
        return 0.0
    total = 0.0
    score = 0.0
    for mass1, intensity1 in iso1:
        total += intensity1
        best = -1
        best_diff = 1e9
        for idx, (mass2, _i2) in enumerate(iso2):
            diff = abs(mass1 - mass2)
            if diff <= (tolerance_ppm / mass1) and diff < best_diff:
                best_diff = diff
                best = idx
        if best < 0:
            continue
        mass2, intensity2 = iso2[best]
        diff_abundance = abs(1.0 - (intensity1 / intensity2)) if intensity2 else 1.0
        local = 1.0 - (abs(mass1 - mass2) + diff_abundance)
        if local > 0:
            score += local * intensity1
    return score / total if total else 0.0
