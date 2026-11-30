"""Compost mixtures and anaerobic digestion.

Mixture calculations follow Richard and Trautmann, "Getting the Right Mix",
Cornell Waste Management Institute. Carbon and nitrogen are percentages of
dry weight, moisture is a percentage of wet weight, and masses are wet weight.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

import numpy as np

from closedloop.chem import molar_mass, parse_formula

__all__ = ["Material", "MixProperties", "mix_properties", "solve_two_materials", "Buswell", "buswell", "MOLAR_VOLUME_STP_L"]

#: Molar volume of an ideal gas at 0 degC and 1 atm, litres per mole.
MOLAR_VOLUME_STP_L = 22.414


@dataclass(frozen=True)
class Material:
    name: str
    moisture_pct: float
    carbon_pct: float
    nitrogen_pct: float

    def __post_init__(self) -> None:
        if not 0 <= self.moisture_pct < 100:
            raise ValueError("moisture_pct must be in [0, 100)")
        if self.carbon_pct < 0 or self.nitrogen_pct < 0:
            raise ValueError("carbon and nitrogen percentages must be non-negative")


@dataclass(frozen=True)
class MixProperties:
    mass: float
    moisture_pct: float
    cn_ratio: float


def mix_properties(materials: Sequence[Material], masses: Sequence[float]) -> MixProperties:
    """Moisture and C/N ratio of a mixture.

    ``C/N = sum(Q C (100 - M)) / sum(Q N (100 - M))``
    """
    q = np.asarray(masses, dtype=float)
    if len(q) != len(materials) or (q < 0).any() or q.sum() <= 0:
        raise ValueError("give one non-negative mass per material")
    m = np.array([x.moisture_pct for x in materials])
    c = np.array([x.carbon_pct for x in materials])
    n = np.array([x.nitrogen_pct for x in materials])
    nitrogen = float((q * n * (100 - m)).sum())
    if nitrogen <= 0:
        raise ValueError("the mixture contains no nitrogen")
    return MixProperties(float(q.sum()), float((q * m).sum() / q.sum()), float((q * c * (100 - m)).sum() / nitrogen))


def solve_two_materials(fixed: Sequence[Material], fixed_masses: Sequence[float], a: Material, b: Material,
                        target_moisture_pct: float, target_cn: float) -> tuple[float, float]:
    """Masses of two added materials that bring a mixture to both targets.

    Both conditions are linear in the unknown masses, so the solution is
    exact. A ``ValueError`` is raised when no non-negative solution exists.
    """
    def coeffs(x: Material) -> tuple[float, float]:
        dry = 100 - x.moisture_pct
        return x.moisture_pct - target_moisture_pct, dry * (x.carbon_pct - target_cn * x.nitrogen_pct)
    lhs = np.array([[coeffs(a)[0], coeffs(b)[0]], [coeffs(a)[1], coeffs(b)[1]]])
    rhs = -np.array([sum(q * coeffs(x)[i] for x, q in zip(fixed, fixed_masses)) for i in (0, 1)])
    if abs(np.linalg.det(lhs)) < 1e-12:
        raise ValueError("the two materials cannot adjust moisture and C/N independently")
    qa, qb = np.linalg.solve(lhs, rhs)
    if qa < -1e-9 or qb < -1e-9:
        raise ValueError("no non-negative mix reaches both targets with these materials")
    return float(max(qa, 0.0)), float(max(qb, 0.0))


@dataclass(frozen=True)
class Buswell:
    """Per mole of substrate C_cH_hO_oN_n."""

    water_consumed: float
    methane: float
    carbon_dioxide: float
    ammonia: float
    methane_fraction: float
    methane_l_per_g: float
    cod_g_per_g: float


def buswell(formula: str) -> Buswell:
    """Theoretical products of complete anaerobic digestion (Buswell equation).

    ``C_cH_hO_oN_n + (c - h/4 - o/2 + 3n/4) H2O ->
    (c/2 + h/8 - o/4 - 3n/8) CH4 + (c/2 - h/8 + o/4 + 3n/8) CO2 + n NH3``

    The yield is an upper bound: it assumes complete conversion and no carbon
    going to new cells. Gas volume is at 0 degC and 1 atm.
    """
    counts, charge = parse_formula(formula)
    extra = set(counts) - {"C", "H", "O", "N"}
    if extra or charge:
        raise ValueError("the substrate must be a neutral compound of C, H, O, and N")
    c, h, o, n = (counts.get(k, 0.0) for k in "CHON")
    if c <= 0:
        raise ValueError("the substrate must contain carbon")
    ch4 = c / 2 + h / 8 - o / 4 - 3 * n / 8
    co2 = c / 2 - h / 8 + o / 4 + 3 * n / 8
    if ch4 < 0 or co2 < 0:
        raise ValueError("this composition gives a negative product and cannot be digested as written")
    mm = molar_mass(formula)
    cod = (c + h / 4 - o / 2 - 3 * n / 4) * 31.998
    return Buswell(c - h / 4 - o / 2 + 3 * n / 4, ch4, co2, n, ch4 / (ch4 + co2), ch4 * MOLAR_VOLUME_STP_L / mm, cod / mm)
