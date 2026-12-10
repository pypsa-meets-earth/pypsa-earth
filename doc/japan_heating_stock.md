<!--
SPDX-FileCopyrightText:  PyPSA-Earth and PyPSA-Eur Authors

SPDX-License-Identifier: CC-BY-4.0
-->

# Japan historical heating technology stock (FY2023)

## Motivation

The Japan 2023 model reproduces historical heating fuel consumption,
but its heating capacities are optimised rather than based on the
installed stock. This dataset provides a reference stock for the
historical heating capacity constraints (#72).

## Scope

- Residential and services space and water heating, FY2023.
- Data collection only; the model is not changed.
- Not covered: district heat (#65), biomass supply (#68), spatial
  allocation (#63) and solar thermal (#74).

## Sources

Full register with editions, tables, links, access dates and licences:
`data/japan_heating_stock/sources.csv`.

| Source | Application |
|---|---|
| HPTCJ Data Book 2024 and 2025, §7, §9–13 | Annual shipments (from JRAIA and METI); residential energy by end use and fuel (from EDMC) |
| MOE household CO2 survey FY2023, e-Stat tables 2-1, 2-3, 2-5, 3-1 | Units in use, by region and city class |
| METI production statistics (e-Stat) | Room air conditioner capacity classes |
| JRAIA | Average service life of room air conditioners; detailed statistics are not public |

Licensing: source files are not committed. HPTCJ data are all rights
reserved, and reprinting requires permission; the committed files contain
only values derived from them. MOE and METI data on e-Stat may be reused
with attribution and a statement of modification.

## Method

**Stock.** Where the MOE survey reports units in use, these are used
directly (units per household × 55.7 M households). Otherwise, the stock
is reconstructed from annual shipments since FY1990 with a Weibull
survival curve (shape 2, mean lifetime per technology). Shipment years
missing from HPTCJ (FY1991–94, 1996–99, 2001–04) are interpolated
linearly.

**Capacity.** Thermal capacity = units × rated heating output per unit.
Input capacity = thermal capacity / rated efficiency (COP for heat
pumps). Low and high values combine the ranges of lifetime, household
count, unit rating and efficiency. All parameters are in
`assumptions.csv`.

**Exclusions from the comparison.**

- *Instantaneous water heaters* (gas, kerosene) are rated for peak tap
  flow (about 35 kW), which is not comparable with model capacities.
- *Electric carpets and kotatsu* heat one person, not a room.
- *Gas engine heat pumps* have no model equivalent.
- *Wood stoves* have no model equivalent, because residential biomass
  heat is a fixed demand in the model.

These rows are kept in the dataset and flagged in `coverage_flag`.

**Carrier mapping.** Kerosene and LPG map to `oil`, and city gas to
`gas`. Gas appliances are split between city gas and LPG using the FY2023
residential energy shares (space heating 0.77 city gas, water heating
0.68). Reversible air conditioners are counted once, as space heating
heat pumps. Air-to-air units (room and packaged air conditioners) and
air-to-water heat pump water heaters (EcoCute, commercial units) are kept
as separate technologies. Ownership shares are not used as heat
production shares.

**Geography.** National rows are split between the 10 survey regions
and the 3 city classes in proportion to the survey's weighted units per
household. Services rows remain national. City class 3 (towns, villages
and cities below 50,000) is the closest proxy for the model's rural
heating.

**Heat production.** Residential final energy by end use and fuel is
taken from HPTCJ §7, multiplied by the number of households. Useful
heat applies a conversion efficiency per fuel. Electricity is not
converted, because its split between heat pumps and resistive heating
is unknown.

## Results

Model capacities are link `p_nom_opt` (input side). Model output uses
the model efficiencies (oil 0.90, gas 0.97, resistive 0.90; mean COP 3.4
for air and 3.8 for ground heat pumps). Air and ground heat pumps are
combined, because the model assigns them by location (urban, rural) and
not by heat source.

National capacity, FY2023 (GW, central with range):

| Group | Model input | Reference input | Model output | Reference thermal |
|---|---:|---:|---:|---:|
| Heat pump | 7.5 | 167 (92–281) | 25.5 | 693 (506–938) |
| Oil boiler | 121.4 | 120 (79–176) | 109.3 | 113 (79–148) |
| Gas boiler | 20.7 | 78 (34–131) | 20.0 | 68 (33–106) |
| Resistive heater | 10.0 | 58 (22–72) | 9.0 | 58 (22–72) |

Composition of the reference thermal capacity (GW):

- **Heat pump:** room air conditioners 451, packaged air conditioners
  198, EcoCute 42.
- **Oil boiler:** kerosene heaters 92; LPG share of gas appliances 21.
- **Gas boiler:** city gas hot-water heating units 49; gas stoves 19.
- **Resistive heater:** electric stoves 32; electric water heaters 19;
  storage heaters 7.

Survey cross-check:

| Technology | From shipments | MOE survey | Used |
|---|---:|---:|---|
| Room air conditioners | 125 M | 114–127 M | shipments |
| EcoCute | 6.4 M | 8.4–9.4 M | survey |
| Electric water heaters | 2.0 M | 3.8–4.2 M | survey |
| Kerosene stoves and fan heaters | 41 M | 28–31 M | survey |

The age distribution of room air conditioners in the survey matches the
survival curve within 2 percentage points per 5-year band, except for
units from 2000 or earlier (7% in the survey vs. 3% from the curve).

Findings:

- **Heat pumps.** The installed air conditioner fleet is about 27 times
  the model's heat pump output. Only 69% of air conditioners are used
  for heating (MOE table 3-1), and most operate far below their rated
  output. A minimum capacity based on rated stock therefore requires a
  utilisation assumption (#72, #73).
- **Oil boilers.** The model matches the reference.
- **Gas boilers and resistive heaters.** Model capacity is below the
  reference range.

## Gaps and uncertainty

| Gap | Effect |
|---|---|
| Services boilers (gas, oil, electric) | No source; services gas and oil capacity understated |
| Ground-source heat pumps; heat pump floor heating | No source |
| Missing shipment years | Interpolated; small effect, as most of these units have been retired by FY2023 |
| Unit ratings of electric heaters, commercial water heaters and gas hot-water heating units | Assumed |
| Rated efficiencies | Catalogue values; part-load and seasonal performance ignored |
| City gas vs. LPG | Energy shares applied to unit counts |
| Services vs. industry | HPTCJ §12–13 combine both; all assigned to services |
| Heat production | Residential only, by fuel rather than by technology |

## Reproduction

Download the source files listed in `data/japan_heating_stock/raw/README.md`,
then run:

```bash
python scripts/non_workflow/build_japan_heating_stock.py
```

Requires `pdftotext` (poppler-utils).
