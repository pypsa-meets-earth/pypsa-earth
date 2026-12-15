<!--
SPDX-FileCopyrightText: PyPSA-Earth and PyPSA-Eur Authors

SPDX-License-Identifier: CC-BY-4.0
-->

# Japan heating and cooling reference data

Sourced reference values for representing residential and services heating
and cooling demand in Japan. Values refer to FY2023 unless stated otherwise.

## Heating technology performance

| Parameter | Value | Basis | Source |
|---|---|---|---|
| Room air conditioner, annual COP | 3.3–3.6 (heating and cooling); 2.8–3.1 in well-insulated homes | Simulated from measured COP maps; rated APF 4.9 | SHASE 2014, Niigata University |
| Heat pump water heater (EcoCute), rated | 3.25 (FY2017 shipment-weighted average); 3.41 (FY2025 target); category targets 2.7–3.5 | JIS annual efficiency | METI Top Runner working group report on air conditioners and electric water heaters, 2021-03-03; Tokyo Metropolitan subsidy guide 2025 |
| Heat pump water heater (EcoCute), field | Heat pump unit 2.6 (2.35–2.87); system incl. tank 2.0 (1.67–2.33) | Measured, 2008 models | Nine-city council (Kyuto-kenshi), comparison survey of household water heating equipment, Sep 2010, p.9 |
| Electric room heaters | About 1.0 | Direct conversion | — |
| Electric storage water heater | 0.73–0.79 | Standing losses about 3.8 kWh/day | BRI energy code, ch. 7-5 (2025) |
| Gas water heater, seasonal | 0.70 conventional, 0.84 condensing | HHV | BRI energy code, ch. 7-1 (2024) |
| Kerosene water heater, seasonal | 0.78 conventional, 0.82 condensing | HHV | BRI energy code, ch. 7-1 (2024) |
| Kerosene / gas FF space heater | 0.86 / 0.82 | Top Runner targets | METI stove guide 2021 |
| Commercial once-through boiler | Up to 0.98 | LHV, best available | MOE decarbonisation fact sheet |

Japanese statistics and equipment ratings mostly use gross calorific value
(HHV). Net to gross ratios: city gas 0.902, kerosene 0.937, fuel oil A 0.941,
LPG 0.914 (MOE). Efficiencies applied to UNSD final energy, which is on a net
basis, must be converted accordingly.

## Household heating consumption by fuel

Thousand kcal per household, FY2023 (HPTCJ Data Book 2024, sec. 7, from the
EDMC Handbook 2025).

| Use | Electricity | Solar thermal | Coal etc. | City gas | LPG | Kerosene | Total |
|---|---:|---:|---:|---:|---:|---:|---:|
| Space heating | 635 | 0 | 3 | 244 | 73 | 882 | 1,837 |
| Water heating | 231 | 19 | 4 | 964 | 453 | 283 | 1,954 |

"Coal etc." covers coal, briquettes, firewood, charcoal, heat and other.

Total household consumption is 7,280 thousand kcal: electricity 53.0%, city
gas 20.1%, LPG 10.5%, kerosene 16.0%, other 0.4%. End-use shares: space heating
25.2%, water heating 26.8%, cooling 4.2%, cooking 9.5%, lighting and appliances
34.2% (METI energy education material, based on the EDMC Handbook).

## Household heating device shares

| Device | Share of households (%) |
|---|---:|
| Air conditioner | 39.4 |
| Kerosene heater | 21.1 |
| Electric carpet / kotatsu | 16.4 |
| Electric stove | 7.2 |
| Electric floor heating | 0.8 |
| Electric storage heater | 0.7 |

These are shares of households by **most-used** heating device
(MOE household CO2 survey FY2023, fig. 2-45), not ownership or energy shares.

## Cooling

| Sector | Value | Source |
|---|---|---|
| Services | 31.0 thousand kcal/m2 (electricity 16.3, gas 13.2, heat 1.5); 15.5% of services final energy | HPTCJ Data Book 2024, sec. 8 |
| Residential | 4.2% of household final energy, all electricity | HPTCJ Data Book 2024, sec. 7 |

## Data gaps in UNSD

| Item | UNSD 2023 | Independent source |
|---|---|---|
| Services fuelwood | 5.34 million m3 (about 13.6 TWh) | About 0.6 TWh of wood in commercial and public services, almost all for hot water and space heating (MAFF woody biomass survey 2023) |
| Services purchased heat | 0 | 2.6 TWh heat and 3.9 TWh cooling sold by heat supply companies (HPTCJ Data Book 2024, sec. 16) |
