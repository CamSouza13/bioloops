# bioloops

Balances for algae cultures, compost mixes, anaerobic digesters, and insect bioconversion.

Status: version 0.1.0. Not published to PyPI.

## Install

```
pip install -e ".[test]"
pytest
```

Requires Python 3.10 or later, NumPy, SciPy, pandas, and `closedloop`.

## Modules

### `bioloops.compost`

```python
import bioloops as bl

grass = bl.Material("grass", moisture_pct=77, carbon_pct=45, nitrogen_pct=2.4)
leaves = bl.Material("leaves", 35, 50, 0.75)
scraps = bl.Material("food scraps", 80, 42, 5.0)

bl.mix_properties([grass, leaves], [10, 10])              # moisture and C/N of a mix
bl.solve_two_materials([grass], [10], leaves, scraps,      # masses that hit both targets
                       target_moisture_pct=60, target_cn=30)

b = bl.buswell("C6H12O6")                                  # theoretical digestion products
b.methane, b.carbon_dioxide, b.methane_fraction, b.methane_l_per_g
```

Carbon and nitrogen are percentages of dry weight. Moisture is a percentage of wet weight. Masses are wet weight. The Buswell yield is an upper bound: it assumes complete conversion and no carbon going to new cells.

### `bioloops.algae`

`gas_exchange` gives the oxygen released, carbon dioxide fixed, nitrogen taken up, and water consumed for a given dry biomass production and elemental composition. `chemostat_steady_state` gives substrate, biomass, productivity, and the washout limit of a Monod continuous culture.

### `bioloops.insects`

`bioconversion` closes the dry matter budget of a rearing batch from substrate, larvae, and frass masses, and closes the nitrogen budget when the three nitrogen fractions are given. It rejects budgets in which outputs exceed inputs.

## Validation

- The compost solver reproduces the worked example of the Cornell Waste Management Institute: 10 kg of grass needs 13.31 kg of leaves and 8.14 kg of food scraps to reach 60 percent moisture and a C/N ratio of 30.
- The Buswell equation balances for C, H, O, and N on five test substrates, and gives 0.35 litres of methane per gram of chemical oxygen demand, the standard figure.
- The chemostat steady state matches a long run of the dynamic model.
- Algae gas exchange conserves mass.

## Limits

- No parameter values are included for any organism or material. Elemental compositions, yields, growth constants, and nitrogen fractions are inputs.
- No light-limited algae growth model, no compost temperature or time course, and no digester kinetics.

## References

- Richard, T. L., and N. M. Trautmann. Getting the Right Mix: Calculations for Thermophilic Composting. Cornell Waste Management Institute.
- Buswell, A. M., and H. F. Mueller. 1952. Mechanism of methane fermentation. Industrial and Engineering Chemistry 44:550-552.

## License

MIT.
