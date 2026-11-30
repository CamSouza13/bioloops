import numpy as np
import pytest
from scipy.integrate import solve_ivp

import bioloops as bl
from closedloop.chem import molar_mass
from closedloop.sim import System

# Worked example from the Cornell Waste Management Institute page
# "Solving the Moisture and Carbon-Nitrogen Equations Simultaneously".
GRASS = bl.Material("grass", 77, 45, 2.4)
LEAVES = bl.Material("leaves", 35, 50, 0.75)
SCRAPS = bl.Material("food scraps", 80, 42, 5.0)


def test_cornell_simultaneous_solution():
    leaves, scraps = bl.solve_two_materials([GRASS], [10.0], LEAVES, SCRAPS, target_moisture_pct=60, target_cn=30)
    assert leaves == pytest.approx(13.31, abs=0.01)
    assert scraps == pytest.approx(8.14, abs=0.01)
    mix = bl.mix_properties([GRASS, LEAVES, SCRAPS], [10.0, leaves, scraps])
    assert mix.moisture_pct == pytest.approx(60.0)
    assert mix.cn_ratio == pytest.approx(30.0)


def test_mix_formula_by_hand():
    mix = bl.mix_properties([GRASS, LEAVES], [10.0, 10.0])
    expected = (10 * 45 * 23 + 10 * 50 * 65) / (10 * 2.4 * 23 + 10 * 0.75 * 65)
    assert mix.cn_ratio == pytest.approx(expected)
    assert mix.moisture_pct == pytest.approx(56.0)


def test_unreachable_mix_is_rejected():
    with pytest.raises(ValueError):
        bl.solve_two_materials([GRASS], [10.0], SCRAPS, bl.Material("manure", 80, 40, 4.0), 40, 30)


@pytest.mark.parametrize("formula", ["C6H12O6", "C2H4O2", "C3H7NO2", "C5H7O2N", "C16H32O2"])
def test_buswell_equation_balances(formula):
    b = bl.buswell(formula)
    stoich = {("x", formula): -1, ("x", "H2O"): -b.water_consumed, ("x", "CH4"): b.methane, ("x", "CO2"): b.carbon_dioxide}
    if b.ammonia:
        stoich[("x", "NH3")] = b.ammonia
    net = System().imbalance(stoich)
    assert all(abs(v) < 1e-12 for v in net.values()), net


def test_glucose_gives_equal_methane_and_carbon_dioxide():
    b = bl.buswell("C6H12O6")
    assert (b.methane, b.carbon_dioxide, b.water_consumed) == pytest.approx((3.0, 3.0, 0.0))
    assert b.methane_fraction == pytest.approx(0.5)


@pytest.mark.parametrize("formula", ["C6H12O6", "C2H4O2", "C3H7NO2", "C16H32O2"])
def test_methane_per_unit_cod(formula):
    b = bl.buswell(formula)
    # One mole of methane carries 64 g of oxygen demand, so 1 kg of COD
    # corresponds to 250 g of methane, about 0.35 m3 at standard conditions.
    litres_per_g_cod = b.methane_l_per_g / b.cod_g_per_g
    assert litres_per_g_cod == pytest.approx(22.414 / 63.996, rel=1e-9)
    assert litres_per_g_cod == pytest.approx(0.35, abs=0.001)


def test_buswell_input_validation():
    for bad in ("NaCl", "NH4+", "CO2"):
        if bad == "CO2":
            assert bl.buswell(bad).methane == 0
        else:
            with pytest.raises(ValueError):
                bl.buswell(bad)


def test_algae_gas_exchange_carbohydrate():
    g = bl.gas_exchange(30.026)
    assert g.o2_released == pytest.approx(31.998)
    assert g.co2_fixed == pytest.approx(44.009)
    assert g.nitrogen_taken_up == 0
    assert g.water_consumed == pytest.approx(18.015)


def test_algae_gas_exchange_conserves_mass():
    g = bl.gas_exchange(100.0, 1.8, 0.5, 0.2, "nitrate")
    hno3 = g.nitrogen_taken_up / 14.007 * molar_mass("HNO3")
    assert g.co2_fixed + g.water_consumed + hno3 == pytest.approx(100.0 + g.o2_released)


def test_chemostat_matches_long_run_of_the_dynamic_model():
    D, mu, ks, s_in, y = 0.3, 1.0, 2.0, 20.0, 0.5
    ss = bl.chemostat_steady_state(D, mu, ks, s_in, y)

    def rhs(_, v):
        s, x = v
        growth = mu * s / (ks + s) * x
        return [D * (s_in - s) - growth / y, growth - D * x]
    sol = solve_ivp(rhs, (0, 400), [s_in, 0.1], rtol=1e-10, atol=1e-12)
    assert sol.y[0, -1] == pytest.approx(ss.substrate, rel=1e-6)
    assert sol.y[1, -1] == pytest.approx(ss.biomass, rel=1e-6)
    assert ss.productivity == pytest.approx(D * ss.biomass)
    assert not ss.washed_out


def test_chemostat_washout():
    ss = bl.chemostat_steady_state(0.95, 1.0, 2.0, 20.0, 0.5)
    assert ss.critical_dilution_rate == pytest.approx(20 / 22)
    assert ss.washed_out and ss.biomass == 0 and ss.substrate == 20.0


def test_bioconversion_budget():
    b = bl.bioconversion(100.0, 18.0, 45.0, 0.03, 0.07, 0.035)
    assert b.lost_dm == pytest.approx(37.0)
    assert b.bioconversion_rate == pytest.approx(0.18)
    assert b.substrate_reduction == pytest.approx(0.55)
    assert b.nitrogen_in == pytest.approx(3.0)
    assert b.nitrogen_in_larvae + b.nitrogen_in_frass + b.nitrogen_lost == pytest.approx(b.nitrogen_in)
    assert b.nitrogen_lost == pytest.approx(3.0 - 1.26 - 1.575)


def test_bioconversion_rejects_impossible_budgets():
    with pytest.raises(ValueError, match="exceed the substrate"):
        bl.bioconversion(100.0, 60.0, 50.0)
    with pytest.raises(ValueError, match="nitrogen"):
        bl.bioconversion(100.0, 18.0, 45.0, 0.01, 0.07, 0.035)
    with pytest.raises(ValueError, match="all three"):
        bl.bioconversion(100.0, 18.0, 45.0, 0.03)
