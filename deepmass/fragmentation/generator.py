#!/usr/bin/env python3
"""Structure-based fragment candidate generator (bitset implementation).

A target is a unique product-ion m/z with one or more structural explanations:
  * single acyclic bond cleavage (both sides, cation/anion variants),
  * two-bond cleavage (ring opening, ring+substituent, local acyclic pairs),
  * common neutral losses from the precursor ion,
  * optional evidence targets supplied by the caller (see evidence.py).

Ion m/z convention (F = neutral fragment formula after capping the cut bonds):
  positive: [F]+  = M(F) - e      [F+H]+ = M(F) + m_proton   [F-H]+ = M(F) - m_H - e
  negative: [F]-  = M(F) + e      [F-H]- = M(F) - m_proton   [F+H]- = M(F) + m_H + e
"""
from __future__ import annotations

import re
from collections import defaultdict

import numpy as np
from rdkit import Chem, RDLogger

from deepmass.fragmentation.insilico import (
    bde_lookup,
    hydrogen_rearrangement_penalty,
)

RDLogger.DisableLog("rdApp.*")

# --- optional in-silico descriptors are not needed here ----------------------
# The mechanism score only consumes fragment m/z, so the MS-DIAL/MetFrag
# descriptor hooks of the MSMine original are intentionally not imported; the
# remaining descriptor fields keep neutral defaults.
PROTON = 1.007276466621
H_ATOM = 1.00782503223
ELECTRON = 0.000548579909
MONO = {
    "C": 12.0, "H": H_ATOM, "N": 14.00307400443, "O": 15.99491461957,
    "S": 31.9720711744, "P": 30.97376199842, "F": 18.99840316273,
    "Cl": 34.968852682, "Br": 78.9183376, "I": 126.9044719, "Na": 22.98976928,
    "K": 38.96370649, "Si": 27.97692653465,
}
FORMULA_RE = re.compile(r"([A-Z][a-z]?)(\d*)")
ELEMENTS = ["C", "N", "O", "S", "P", "F", "Cl", "Br", "I"]

# functional-group composition features (fragment / lost complement)
FG_SMARTS = {
    "hydroxyl": "[OX2H1]",
    "phenol": "[c][OX2H1]",
    "carboxyl": "[CX3](=[OX1])[OX2H1,OX1-]",
    "ester": "[CX3](=[OX1])[OX2H0][#6]",
    "amide": "[NX3][CX3](=[OX1])[#6]",
    "amine": "[NX3;H2,H1;!$(NC=O);!$(N=*)]",
    "ether": "[OD2]([#6])[#6]",
    "ketone": "[#6][CX3](=[OX1])[#6]",
    "aromatic_ring": "c1ccccc1",
    "sugar_ring": "[CX4;R]1[OX2;R][CX4;R][CX4;R][CX4;R][CX4;R]1",
    "sulfate": "[SX4](=[OX1])(=[OX1])([OX2])[OX2]",
    "phosphate": "[PX4](=[OX1])([OX2])[OX2]",
    "lactone": "[CX3](=[OX1])[OX2H0][#6;R]",
    "n_heterocycle": "[n,N;R]",
    "peptide_bond": "[NX3][CX3](=[OX1])[#6]",
    "glycosidic_link": "[CX4;R]([OX2;R])[OX2][#6]",
}
FG_PATTERNS = {k: Chem.MolFromSmarts(v) for k, v in FG_SMARTS.items()}
FG_FRAG_FEATURES = [f"frag_fg_{k}" for k in FG_SMARTS]
FG_LOSS_FEATURES = [f"loss_fg_{k}" for k in FG_SMARTS]

# common neutral losses (formula -> counts); also generated as pairs
LOSSES = {
    "H2O": {"H": 2, "O": 1}, "NH3": {"H": 3, "N": 1}, "CO": {"C": 1, "O": 1},
    "CO2": {"C": 1, "O": 2}, "HCOOH": {"C": 1, "H": 2, "O": 2},
    "CH3COOH": {"C": 2, "H": 4, "O": 2}, "CH3OH": {"C": 1, "H": 4, "O": 1},
    "C2H4": {"C": 2, "H": 4}, "C2H5OH": {"C": 2, "H": 6, "O": 1},
    "CH2O": {"C": 1, "H": 2, "O": 1}, "C2H2O": {"C": 2, "H": 2, "O": 1},
    "C3H6": {"C": 3, "H": 6}, "C4H8": {"C": 4, "H": 8},
    "C5H8": {"C": 5, "H": 8}, "SO2": {"S": 1, "O": 2}, "SO3": {"S": 1, "O": 3},
    "H2SO4": {"H": 2, "S": 1, "O": 4}, "H3PO4": {"H": 3, "P": 1, "O": 4},
    "HPO3": {"H": 1, "P": 1, "O": 3}, "C6H10O5": {"C": 6, "H": 10, "O": 5},
    "C6H10O4": {"C": 6, "H": 10, "O": 4}, "C6H8O6": {"C": 6, "H": 8, "O": 6},
    "C6H12O6": {"C": 6, "H": 12, "O": 6}, "C12H22O11": {"C": 12, "H": 22, "O": 11},
    "C5H8O4": {"C": 5, "H": 8, "O": 4}, "C4H8O": {"C": 4, "H": 8, "O": 1},
    "C2H2": {"C": 2, "H": 2}, "CH4": {"C": 1, "H": 4}, "C2H6": {"C": 2, "H": 6},
    "C3H8": {"C": 3, "H": 8}, "C4H10": {"C": 4, "H": 10},
    "C9H6O2": {"C": 9, "H": 6, "O": 2},
}
LOSS_PAIRS = [
    ("H2O", "H2O"), ("H2O", "CO"), ("H2O", "CO2"), ("H2O", "NH3"),
    ("H2O", "CH3OH"), ("H2O", "C2H4"), ("CO", "CO2"), ("H2O", "HCOOH"),
    ("H2O", "CH3COOH"), ("NH3", "CO"), ("SO2", "H2O"), ("H2O", "CH2O"),
    ("C2H4", "H2O"), ("H2O", "C6H10O5"), ("CO2", "H2O"),
]
COMMON_LOSS_MASSES = sorted({
    sum(MONO.get(e, 0.0) * n for e, n in counts.items())
    for counts in LOSSES.values()
})
COMMON_LOSS_MASSES = np.asarray(COMMON_LOSS_MASSES)

# feature order must stay fixed between training and prediction
FEATURE_NAMES = [
    "mz", "neutral_mass", "n_heavy", "n_C", "n_N", "n_O", "n_S", "n_P", "n_hal",
    "n_H", "dbe", "frac_ring", "frac_arom", "n_hetero", "hc", "oc", "nc",
    "n_ring_frag", "origin_single", "origin_double", "origin_loss", "origin_evidence",
    "origin_analog",
    "n_cuts", "variant", "ion_even", "cut_arom", "cut_ring", "cut_hetero",
    "cut_order_sum", "comp_heavy", "loss_mass", "is_common_loss", "n_explan",
    "q_polarity", "q_class", "q_n_heavy", "q_n_rings", "q_n_arom", "q_has_N",
    "q_has_O", "q_has_S", "q_has_P", "q_has_hal", "precursor", "q_dbe",
    "n_elem_nonzero", "frac_O_frag", "frac_N_frag", "loss_over_prec",
    "frag_basic_site", "frag_acid_site", "q_basic_sites", "q_acid_sites",
    "frag_site_n", "comp_site_n", "charge_retention", "site_balance",
    "cut_allylic", "cut_benzylic", "cut_carbonyl", "frag_arom_rings",
    "loss_water", "loss_co2", "loss_nh3", "loss_sugar",
    "cut_magma_score", "cut_bde_energy", "metfrag_energy",
    "hr_likelihood", "hr_ee", "hr_hr", "hr_abs_i", "hr_avail",
    "mf_adduct", "mf_radical", "mf_h_ok", "mf_depth_ok",
] + FG_FRAG_FEATURES + FG_LOSS_FEATURES
FEATURE_INDEX = {n: i for i, n in enumerate(FEATURE_NAMES)}
QUERY_FEATURES = ["q_polarity", "q_class", "q_n_heavy", "q_n_rings", "q_n_arom",
                  "q_has_N", "q_has_O", "q_has_S", "q_has_P", "q_has_hal",
                  "precursor", "q_dbe"]


def copy_query_context(dst: dict, src: dict) -> None:
    for n in QUERY_FEATURES:
        dst[n] = src.get(n, 0.0)


def parse_formula(formula: str) -> dict[str, int]:
    out: dict[str, int] = {}
    for el, num in FORMULA_RE.findall(formula or ""):
        if not el:
            continue
        out[el] = out.get(el, 0) + (int(num) if num else 1)
    return out


def formula_mass(counts: dict[str, int]) -> float | None:
    total = 0.0
    for el, n in counts.items():
        if el not in MONO:
            return None
        total += MONO[el] * n
    return total


def describe_formula(counts: dict[str, int]) -> dict:
    """Descriptors for a target known only by formula (loss/evidence candidates)."""
    c = counts.get("C", 0)
    n = counts.get("N", 0)
    o = counts.get("O", 0)
    h = counts.get("H", 0)
    hal = sum(counts.get(e, 0) for e in ("F", "Cl", "Br", "I"))
    heavy = sum(v for k, v in counts.items() if k != "H")
    mass = formula_mass(counts) or 0.0
    dbe = c + 1 - (h + hal) / 2.0 + n / 2.0
    return {
        "mass": mass, "n_heavy": heavy, "n_C": c, "n_N": n, "n_O": o,
        "n_S": counts.get("S", 0), "n_P": counts.get("P", 0), "n_hal": hal,
        "n_H": h, "dbe": dbe, "n_hetero": n + o + counts.get("S", 0) + counts.get("P", 0) + hal,
        "n_ring_frag": 0, "frac_ring": 0.0, "frac_arom": 0.0,
    }


class Fragmenter:
    def __init__(self, smiles: str, polarity: str, precursor: float,
                 formula: str | None = None, class_code: int = 0,
                 max_pairs: int = 320):
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise ValueError("bad smiles")
        self.mol = mol
        self.polarity = polarity
        self.sign = 1 if polarity == "positive" else -1
        self.precursor = float(precursor)
        self.class_code = class_code
        self.max_pairs = max_pairs
        self.formula = formula or ""
        self.total = parse_formula(self.formula) if self.formula else {}

        self.n = mol.GetNumAtoms()
        # guard against pathological large molecules: cap pair enumeration
        self.large = self.n > 80
        self.skip_local_pairs = self.n > 120
        self.skip_double = self.n > 100
        if self.large:
            self.max_pairs = min(max_pairs, 80)
        elif self.n > 60:
            self.max_pairs = min(max_pairs, 120)
        self.adj = [0] * self.n
        self.h_count = [0] * self.n
        self.ring_mask = 0
        self.arom_mask = 0
        self.hetero_mask = 0
        self.basic_mask = 0
        self.acid_mask = 0
        self.elem_masks: dict[str, int] = defaultdict(int)
        self.h_masks = [0, 0, 0, 0]
        for atom in mol.GetAtoms():
            i = atom.GetIdx()
            el = atom.GetSymbol()
            self.elem_masks[el] |= 1 << i
            h = atom.GetTotalNumHs()
            self.h_count[i] = h
            self.h_masks[min(h, 3)] |= 1 << i
            if atom.IsInRing():
                self.ring_mask |= 1 << i
            if atom.GetIsAromatic():
                self.arom_mask |= 1 << i
            if el not in ("C", "H"):
                self.hetero_mask |= 1 << i
            if el == "N":
                is_amide = any(
                    nb.GetSymbol() == "C" and any(
                        b.GetBondTypeAsDouble() >= 1.9 and b.GetOtherAtom(nb).GetSymbol() == "O"
                        for b in nb.GetBonds())
                    for nb in atom.GetNeighbors())
                if not is_amide or atom.GetFormalCharge() > 0:
                    self.basic_mask |= 1 << i
            elif el == "O":
                acid = False
                for nb in atom.GetNeighbors():
                    if nb.GetSymbol() in ("S", "P"):
                        acid = True
                    elif nb.GetSymbol() == "C" and atom.GetTotalNumHs() > 0:
                        if nb.GetIsAromatic():
                            acid = True
                        if any(b.GetBondTypeAsDouble() >= 1.9 and b.GetOtherAtom(nb).GetSymbol() == "O"
                               for b in nb.GetBonds()):
                            acid = True
                if acid:
                    self.acid_mask |= 1 << i
        self.bonds = []
        for b in mol.GetBonds():
            i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            order = b.GetBondTypeAsDouble()
            ring = b.IsInRing()
            self.bonds.append((i, j, order, ring))
            self.adj[i] |= 1 << j
            self.adj[j] |= 1 << i
        self.full_mask = (1 << self.n) - 1
        self.ring_atom_sets = [sum(1 << i for i in r) for r in mol.GetRingInfo().AtomRings()]
        self.arom_ring_masks = [mask for mask, r in zip(self.ring_atom_sets, mol.GetRingInfo().AtomRings())
                                if all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in r)]
        self.q_basic_sites = self.basic_mask.bit_count()
        self.q_acid_sites = self.acid_mask.bit_count()
        self.fg_masks: dict[str, int] = {}
        for key, patt in FG_PATTERNS.items():
            m = 0
            if patt is not None:
                for match in mol.GetSubstructMatches(patt):
                    for i in match:
                        m |= 1 << i
            self.fg_masks[key] = m
        self.ring_bond_sets = []
        for r in mol.GetRingInfo().AtomRings():
            rs = set(r)
            self.ring_bond_sets.append({bi for bi, (i, j, _, _) in enumerate(self.bonds)
                                        if i in rs and j in rs})

        # query descriptors
        self.q_n_heavy = self.n
        self.q_n_rings = mol.GetRingInfo().NumRings()
        self.q_n_arom = int(self.arom_mask.bit_count())
        self.q_polarity = 1.0 if polarity == "positive" else 0.0
        self.q_has = {e: 1.0 if el in self.elem_masks else 0.0
                      for e, el in (("N", "N"), ("O", "O"), ("S", "S"),
                                    ("P", "P"), ("hal", None))}
        self.q_has["hal"] = 1.0 if any(e in self.elem_masks for e in ("F", "Cl", "Br", "I")) else 0.0
        self.q_dbe = (self.total.get("C", 0) + 1
                      - (self.total.get("H", 0) + sum(self.total.get(e, 0) for e in ("F", "Cl", "Br", "I"))) / 2.0
                      + self.total.get("N", 0) / 2.0) if self.total else 0.0

    # -- graph --------------------------------------------------------------
    def components(self, removed: tuple[int, ...]) -> list[int]:
        if not removed:
            return [self.full_mask]
        block = [0] * self.n
        for bi in removed:
            i, j = self.bonds[bi][0], self.bonds[bi][1]
            block[i] |= 1 << j
            block[j] |= 1 << i
        remaining = self.full_mask
        comps = []
        while remaining:
            start = remaining & -remaining
            seen = start
            frontier = start
            while frontier:
                nxt = 0
                f = frontier
                while f:
                    b = f & -f
                    i = b.bit_length() - 1
                    f ^= b
                    nxt |= self.adj[i] & ~block[i]
                nxt &= ~seen
                seen |= nxt
                frontier = nxt
            comps.append(seen)
            remaining &= ~seen
        return comps

    def piece_counts(self, mask: int) -> dict[str, int]:
        counts = {}
        for el in ELEMENTS:
            c = (mask & self.elem_masks.get(el, 0)).bit_count()
            if c:
                counts[el] = c
        h = ((mask & self.h_masks[1]).bit_count()
             + 2 * (mask & self.h_masks[2]).bit_count()
             + 3 * (mask & self.h_masks[3]).bit_count())
        if h:
            counts["H"] = h
        return counts

    def piece_descriptors(self, mask: int, counts: dict[str, int]) -> dict:
        desc = describe_formula(counts)
        heavy = desc["n_heavy"]
        ring_atoms = (mask & self.ring_mask).bit_count()
        arom = (mask & self.arom_mask).bit_count()
        desc["frac_ring"] = ring_atoms / heavy if heavy else 0.0
        desc["frac_arom"] = arom / heavy if heavy else 0.0
        desc["n_ring_frag"] = sum(1 for rm in self.ring_atom_sets if (rm & mask) == rm)
        desc["frag_basic_site"] = float((mask & self.basic_mask) != 0)
        desc["frag_acid_site"] = float((mask & self.acid_mask) != 0)
        desc["frag_arom_rings"] = sum(1 for rm in self.arom_ring_masks if (rm & mask) == rm)
        desc["fg_mask"] = mask
        return desc

    def cut_features(self, removed: tuple[int, ...]) -> dict:
        arom = ring = hetero = allylic = benzylic = carbonyl = 0
        order = 0.0
        magma = 0.0
        bde = 0.0
        for bi in removed:
            i, j, o, is_ring = self.bonds[bi]
            order += o
            bond = self.mol.GetBondBetweenAtoms(i, j)
            is_arom = bond.GetIsAromatic()
            arom += int(is_arom)
            ring += int(is_ring)
            sym_i = self.mol.GetAtomWithIdx(i).GetSymbol()
            sym_j = self.mol.GetAtomWithIdx(j).GetSymbol()
            base = 3.0 if is_arom else o
            magma += base * (2.0 if (sym_i == "C" and sym_j == "C") else 1.0)
            bde += bde_lookup(sym_i, sym_j, o, is_arom)
            for idx in (i, j):
                atom = self.mol.GetAtomWithIdx(idx)
                if atom.GetSymbol() not in ("C", "H"):
                    hetero += 1
                for nb in atom.GetNeighbors():
                    if nb.GetIdx() == (j if idx == i else i):
                        continue
                    nbond = self.mol.GetBondBetweenAtoms(idx, nb.GetIdx())
                    if nbond.GetIsAromatic():
                        benzylic += 1
                        break
                    if nbond.GetBondTypeAsDouble() >= 1.9 and nb.GetSymbol() == "C":
                        allylic += 1
                        break
                    if nb.GetSymbol() == "C" and any(
                            b.GetBondTypeAsDouble() >= 1.9 and b.GetOtherAtom(nb).GetSymbol() == "O"
                            for b in nb.GetBonds()):
                        carbonyl += 1
                        break
        return {"cut_arom": arom, "cut_ring": ring, "cut_hetero": hetero,
                "cut_order_sum": order, "cut_allylic": allylic,
                "cut_benzylic": benzylic, "cut_carbonyl": carbonyl,
                "cut_magma_score": magma, "cut_bde_energy": bde}

    # -- target construction ------------------------------------------------
    def _make_target(self, mz: float, desc: dict, origin: str, variant: int,
                     n_cuts: int, cut: dict | None, comp_heavy: float) -> dict:
        loss = self.precursor - mz
        common = 0
        if len(COMMON_LOSS_MASSES) and 0 < loss < 700:
            idx = int(np.searchsorted(COMMON_LOSS_MASSES, loss))
            for k in (idx - 1, idx):
                if 0 <= k < len(COMMON_LOSS_MASSES) and abs(COMMON_LOSS_MASSES[k] - loss) <= 0.05:
                    common = 1
                    break
        dbe = desc.get("dbe", 0.0)
        ion_dbe = dbe - variant / 2.0
        heavy = max(1, desc.get("n_heavy", 0))
        mask = desc.get("fg_mask")
        site_mask = self.basic_mask if self.polarity == "positive" else self.acid_mask
        if mask is not None:
            comp_mask = self.full_mask & ~mask
            fs = (mask & site_mask).bit_count()
            cs = (comp_mask & site_mask).bit_count()
        else:
            fs = cs = 0
        f = {
            "mz": mz, "neutral_mass": desc.get("mass", 0.0),
            "n_heavy": desc.get("n_heavy", 0), "n_C": desc.get("n_C", 0),
            "n_N": desc.get("n_N", 0), "n_O": desc.get("n_O", 0),
            "n_S": desc.get("n_S", 0), "n_P": desc.get("n_P", 0),
            "n_hal": desc.get("n_hal", 0), "n_H": desc.get("n_H", 0),
            "dbe": dbe, "frac_ring": desc.get("frac_ring", 0.0),
            "frac_arom": desc.get("frac_arom", 0.0),
            "n_hetero": desc.get("n_hetero", 0),
            "hc": desc.get("n_H", 0) / heavy, "oc": desc.get("n_O", 0) / heavy,
            "nc": desc.get("n_N", 0) / heavy,
            "n_ring_frag": desc.get("n_ring_frag", 0),
            "origin_single": float(origin == "single"),
            "origin_double": float(origin == "double"),
            "origin_loss": float(origin == "loss"),
            "origin_evidence": float(origin == "evidence"),
            "origin_analog": 0.0,
            "n_cuts": n_cuts,
            "variant": float(variant),
            "ion_even": float(abs(ion_dbe - round(ion_dbe)) < 0.01),
            "cut_arom": cut.get("cut_arom", 0) if cut else 0,
            "cut_ring": cut.get("cut_ring", 0) if cut else 0,
            "cut_hetero": cut.get("cut_hetero", 0) if cut else 0,
            "cut_order_sum": cut.get("cut_order_sum", 0.0) if cut else 0.0,
            "cut_magma_score": cut.get("cut_magma_score", 0.0) if cut else 0.0,
            "cut_bde_energy": cut.get("cut_bde_energy", 0.0) if cut else 0.0,
            "metfrag_energy": (cut.get("cut_bde_energy", 0.0) if cut else 0.0)
                              + 100.0 * abs(variant),
            "hr_likelihood": 0.0, "hr_ee": 0.0, "hr_hr": 0.0,
            "hr_abs_i": 0.0, "hr_avail": 0.0,
            "mf_adduct": 1.0 if (origin != "loss" and variant in (-2, -1, 1)) else 0.0,
            "mf_radical": 1.0 if (origin != "loss" and variant == 0) else 0.0,
            "mf_h_ok": 1.0 if (origin != "loss" and abs(variant) <= 2) else 0.0,
            "mf_depth_ok": 1.0 if (origin != "loss" and n_cuts <= 2) else 0.0,
            "comp_heavy": comp_heavy,
            "loss_mass": loss, "is_common_loss": common, "n_explan": 1,
            "q_polarity": self.q_polarity, "q_class": float(self.class_code),
            "q_n_heavy": float(self.q_n_heavy), "q_n_rings": float(self.q_n_rings),
            "q_n_arom": float(self.q_n_arom), "q_has_N": self.q_has["N"],
            "q_has_O": self.q_has["O"], "q_has_S": self.q_has["S"],
            "q_has_P": self.q_has["P"], "q_has_hal": self.q_has["hal"],
            "precursor": self.precursor, "q_dbe": self.q_dbe,
            "n_elem_nonzero": sum(1 for e in ELEMENTS if desc.get("n_" + e, 0)),
            "frac_O_frag": desc.get("n_O", 0) / heavy,
            "frac_N_frag": desc.get("n_N", 0) / heavy,
            "loss_over_prec": loss / self.precursor if self.precursor else 0.0,
            "frag_basic_site": desc.get("frag_basic_site", 0.0),
            "frag_acid_site": desc.get("frag_acid_site", 0.0),
            "q_basic_sites": float(self.q_basic_sites),
            "q_acid_sites": float(self.q_acid_sites),
            "frag_site_n": float(fs),
            "comp_site_n": float(cs),
            "charge_retention": 1.0 if (fs > 0 and cs == 0) else 0.0,
            "site_balance": float(fs - cs),
            "cut_allylic": cut.get("cut_allylic", 0) if cut else 0,
            "cut_benzylic": cut.get("cut_benzylic", 0) if cut else 0,
            "cut_carbonyl": cut.get("cut_carbonyl", 0) if cut else 0,
            "frag_arom_rings": desc.get("frag_arom_rings", 0),
            "loss_water": 1.0 if abs(loss - 18.010565) <= 0.05 else 0.0,
            "loss_co2": 1.0 if abs(loss - 43.989829) <= 0.05 else 0.0,
            "loss_nh3": 1.0 if abs(loss - 17.026549) <= 0.05 else 0.0,
            "loss_sugar": 1.0 if any(abs(loss - m) <= 0.1
                                     for m in (132.042259, 146.057909, 162.052823,
                                               176.032088, 180.063388)) else 0.0,
        }
        fg_mask = desc.get("fg_mask")
        for key in FG_SMARTS:
            present = 1.0 if (fg_mask is not None and (fg_mask & self.fg_masks[key])) else 0.0
            f[f"frag_fg_{key}"] = present
            f[f"loss_fg_{key}"] = (1.0 if (fg_mask is not None and self.fg_masks[key] and not present)
                                   else 0.0)
        return f

    def _variants(self, mass: float, counts: dict[str, int]) -> list[tuple[int, float]]:
        """Ion formula = fragment formula + k H atoms, charge +/-1.

        k = +1 protonated, 0 radical/cation, negative = dehydrogenated.
        """
        h_avail = counts.get("H", 0)
        out = []
        for k in range(-5, 2):
            if h_avail + k < 0:
                continue
            mz = mass + k * H_ATOM - self.sign * ELECTRON
            out.append((k, mz))
        return out

    def _add_piece(self, targets: dict, mask: int, origin: str, n_cuts: int,
                   cut: dict | None, comp_mask: int,
                   removed: tuple[int, ...] = ()) -> None:
        counts = self.piece_counts(mask)
        desc = self.piece_descriptors(mask, counts)
        mass = desc["mass"]
        if mass <= 0:
            return
        elems = []
        for bi in removed:
            i, j, _, _ = self.bonds[bi]
            if (mask >> i) & 1:
                elems.append(self.mol.GetAtomWithIdx(i).GetSymbol())
            if (mask >> j) & 1:
                elems.append(self.mol.GetAtomWithIdx(j).GetSymbol())
        comp_heavy = (comp_mask.bit_count() if comp_mask else 0) - desc["n_heavy"]
        for variant, mz in self._variants(mass, counts):
            if mz < 30.0 or mz > self.precursor + 0.5 or abs(mz - self.precursor) <= 0.5:
                continue
            f = self._make_target(mz, desc, origin, variant, n_cuts, cut, comp_heavy)
            if elems:
                f["hr_avail"] = 1.0
                f["hr_abs_i"] = float(abs(variant))
                # MS-DIAL's i is the number of H removed from the saturated
                # fragment; our variant is the number of H added.
                hr, is_ee, is_hr = hydrogen_rearrangement_penalty(
                    -variant, elems, self.polarity)
                f["hr_likelihood"] = float(hr)
                f["hr_ee"] = float(is_ee)
                f["hr_hr"] = float(is_hr)
            key = int(round(mz * 200.0))  # 0.005 Da bins, merged later
            cur = targets.get(key)
            if cur is None:
                targets[key] = f
            else:
                cur["n_explan"] += 1
                # prefer simpler explanation as representative
                if (f["origin_single"], -f["ion_even"], f["n_cuts"]) > (
                        cur["origin_single"], -cur["ion_even"], cur["n_cuts"]):
                    keep = cur["n_explan"]
                    targets[key] = f
                    targets[key]["n_explan"] = keep

    def _select_pairs(self) -> list[tuple[int, int]]:
        ring_bonds = [bi for bi, b in enumerate(self.bonds) if b[3]]
        acyclic = [bi for bi, b in enumerate(self.bonds) if not b[3]]
        if len(acyclic) > 40:
            acyclic = acyclic[:40]
        pairs: dict[tuple[int, int], int] = {}
        for rb in self.ring_bond_sets:
            bl = sorted(rb)
            for ai in range(len(bl)):
                for bi in range(ai + 1, len(bl)):
                    pairs[(bl[ai], bl[bi])] = 0
                    if len(pairs) >= 2500:
                        break
                if len(pairs) >= 2500:
                    break
            if len(pairs) >= 2500:
                break
        # ring + exocyclic substituent bond
        for rbs in self.ring_bond_sets:
            ring_atoms = set()
            for bi in rbs:
                ring_atoms.add(self.bonds[bi][0])
                ring_atoms.add(self.bonds[bi][1])
            for ab in acyclic:
                i, j = self.bonds[ab][0], self.bonds[ab][1]
                if i in ring_atoms or j in ring_atoms:
                    for rb in rbs:
                        pairs.setdefault((min(rb, ab), max(rb, ab)), 1)
                    if len(pairs) >= 1500:
                        break
            if len(pairs) >= 1500:
                break
        # local acyclic pairs
        if not self.skip_local_pairs:
            for ai, a in enumerate(acyclic):
                if len(pairs) >= 1800:
                    break
                ia, ja = self.bonds[a][0], self.bonds[a][1]
                for b in acyclic[ai + 1:]:
                    ib, jb = self.bonds[b][0], self.bonds[b][1]
                    if self._atom_distance(ia, ib) <= 2 or self._atom_distance(ia, jb) <= 2 \
                            or self._atom_distance(ja, ib) <= 2 or self._atom_distance(ja, jb) <= 2:
                        pairs.setdefault((min(a, b), max(a, b)), 2)
                    if len(pairs) >= 1800:
                        break
        ordered = sorted(pairs.items(), key=lambda kv: (kv[1], kv[0]))
        return [pair for pair, _ in ordered[: self.max_pairs]]

    def _atom_distance(self, a: int, b: int, maxd: int = 4) -> int:
        if a == b:
            return 0
        seen = 1 << a
        frontier = 1 << a
        for d in range(1, maxd + 1):
            nxt = 0
            f = frontier
            while f:
                bit = f & -f
                i = bit.bit_length() - 1
                f ^= bit
                nxt |= self.adj[i]
            nxt &= ~seen
            if (nxt >> b) & 1:
                return d
            seen |= nxt
            frontier = nxt
        return 99

    def _add_losses(self, targets: dict) -> None:
        if not self.total:
            return
        base = dict(self.total)
        base["H"] = base.get("H", 0) + (1 if self.polarity == "positive" else -1)
        if base.get("H", 0) < 0:
            return
        options = [(name, counts) for name, counts in LOSSES.items()]
        combined = []
        for a, b in LOSS_PAIRS:
            tot = defaultdict(int)
            for d in (LOSSES[a], LOSSES[b]):
                for k, v in d.items():
                    tot[k] += v
            combined.append((f"{a}+{b}", dict(tot)))
        for name, counts in options + combined:
            ion = dict(base)
            ok = True
            for el, n in counts.items():
                ion[el] = ion.get(el, 0) - n
                if ion[el] < 0:
                    ok = False
                    break
            if not ok:
                continue
            mass = formula_mass(ion)
            if mass is None:
                continue
            mz = mass - ELECTRON if self.polarity == "positive" else mass + ELECTRON
            if mz < 30.0 or mz > self.precursor + 0.5 or abs(mz - self.precursor) <= 0.5:
                continue
            desc = describe_formula(ion)
            f = self._make_target(mz, desc, "loss", 1, 1, None, 0.0)
            key = int(round(mz * 200.0))
            cur = targets.get(key)
            if cur is None:
                targets[key] = f
            else:
                cur["n_explan"] += 1

    def generate(self) -> list[dict]:
        targets: dict[int, dict] = {}
        # single cuts: acyclic bonds only (ring bonds do not disconnect)
        for bi, (i, j, order, ring) in enumerate(self.bonds):
            if ring:
                continue
            comps = self.components((bi,))
            if len(comps) < 2:
                continue
            cut = self.cut_features((bi,))
            for comp in comps:
                self._add_piece(targets, comp, "single", 1, cut, self.full_mask, (bi,))
        # double cuts
        if not self.skip_double:
            for a, b in self._select_pairs():
                comps = self.components((a, b))
                if len(comps) < 2:
                    continue
                cut = self.cut_features((a, b))
                for comp in comps:
                    self._add_piece(targets, comp, "double", 2, cut, self.full_mask, (a, b))
        self._add_losses(targets)
        out = self._merge_targets(targets)
        return out

    @staticmethod
    def _merge_targets(targets: dict[int, dict]) -> list[dict]:
        items = sorted(targets.items())
        merged: list[dict] = []
        for key, f in items:
            if merged and abs(f["mz"] - merged[-1]["mz"]) <= max(0.01, 10e-6 * f["mz"]):
                rep = merged[-1]
                rep["n_explan"] += f["n_explan"]
                if (f["origin_single"], -f["ion_even"], f["n_cuts"]) > (
                        rep["origin_single"], -rep["ion_even"], rep["n_cuts"]):
                    keep = rep["n_explan"]
                    f["n_explan"] = keep
                    merged[-1] = f
            else:
                merged.append(f)
        return merged


def generate(smiles: str, polarity: str, precursor: float, formula: str | None = None,
             class_code: int = 0, max_pairs: int = 320) -> list[dict]:
    return Fragmenter(smiles, polarity, precursor, formula, class_code, max_pairs).generate()


def vector(features: dict) -> np.ndarray:
    return np.asarray([features[n] for n in FEATURE_NAMES], dtype=np.float32)
