"""Algae and photobioreactor balances."""
from __future__ import annotations

from dataclasses import dataclass

from closedloop.chem import ATOMIC_MASS
from closedloop.sizing import biomass_stoichiometry

__all__ = ["GasExchange", "gas_exchange", "Chemostat", "chemostat_steady_state"]


@dataclass(frozen=True)
class GasExchange:
    """Grams per day."""

    o2_released: float
    co2_fixed: float
    nitrogen_taken_up: float
    water_consumed: float


def gas_exchange(biomass_g_day: float, h: float = 2.0, o: float = 1.0, n: float = 0.0, nitrogen_source: str = "ammonium") -> GasExchange:
    """Gas and nutrient exchange that accompanies a given dry biomass production.

    Biomass is written per mole of carbon as CH_hO_oN_n. The default is
    carbohydrate. Enter a measured elemental composition for a real culture.
    """
    if biomass_g_day < 0:
        raise ValueError("biomass_g_day must be non-negative")
    st = biomass_stoichiometry(h, o, n, nitrogen_source)
    cmol = biomass_g_day / st.molar_mass
    return GasExchange(biomass_g_day * st.o2_per_gram, biomass_g_day * st.co2_per_gram,
                       cmol * n * ATOMIC_MASS["N"], cmol * st.water_consumed * (2 * ATOMIC_MASS["H"] + ATOMIC_MASS["O"]))


@dataclass(frozen=True)
class Chemostat:
    """Steady state of a continuous culture limited by one substrate."""

    substrate: float
    biomass: float
    productivity: float
    critical_dilution_rate: float
    washed_out: bool


def chemostat_steady_state(dilution_rate: float, mu_max: float, ks: float, s_in: float, yield_coefficient: float) -> Chemostat:
    """Monod chemostat at steady state.

    Growth rate is ``mu_max * S / (ks + S)``. At steady state it equals the
    dilution rate, which gives ``S = ks * D / (mu_max - D)`` and
    ``X = Y * (s_in - S)``. Above the critical dilution rate
    ``mu_max * s_in / (ks + s_in)`` the culture washes out.
    Units: rates per unit time, concentrations in any consistent unit.
    """
    if min(dilution_rate, mu_max, ks, s_in, yield_coefficient) <= 0:
        raise ValueError("all parameters must be positive")
    critical = mu_max * s_in / (ks + s_in)
    if dilution_rate >= critical:
        return Chemostat(s_in, 0.0, 0.0, critical, True)
    s = ks * dilution_rate / (mu_max - dilution_rate)
    x = yield_coefficient * (s_in - s)
    return Chemostat(s, x, dilution_rate * x, critical, False)
