<!--
SPDX-FileCopyrightText: PyPSA-Earth and PyPSA-Eur Authors

SPDX-License-Identifier: CC-BY-4.0
-->

# Heat end-use shares and useful heat reconstruction

Set `sector.heat_end_use_shares` to `data/demand/heat_end_use_shares.csv` to enable useful heat reconstruction for countries included in the CSV. The default is `null`, preserving the legacy methodology.

## Japanese calibration data

## Sources

| Source | Application |
|---|---|
| [HPTCJ Data Book 2024](https://www.hptcj.or.jp/download/assets/pdf/DataBook_2024.pdf), section 7, PDF page 12 | FY2023 residential heating consumption by fuel and end use |
| HPTCJ Data Book 2024, section 8, PDF page 13 | FY2023 services heating consumption by fuel and end use |
| [METI energy education materials](https://energy-kyoiku.meti.go.jp/wp-content/themes/energy/assets/pdf/teaching-materials/downloads/type-orange/k2/chu_seito_link.pdf) | Household final energy consumption and fuel shares |
| [MOE household CO2 survey, FY2023](https://www.env.go.jp/earth/ondanka/kateico2tokei/energy/detail/05/), figure 2-46, page 69 | Residential space heating technology distribution |
| [MOE household CO2 survey, FY2023](https://www.env.go.jp/earth/ondanka/kateico2tokei/energy/detail/07/), figure 2-117, page 105 | Residential water heating technology distribution |
| [UNSD Energy Statistics](https://data.un.org/) | National final energy consumption by sector and commodity |
| [Japan heating and cooling reference data](japan-heating-reference-data.md) | Heat pump COPs and heater efficiencies |
| Japan-specific demand growth rates | Projection of final energy consumption |

The HPTCJ figures are based on the EDMC Energy and Economic
Statistics Handbook, 2025 edition.

## Residential heating shares

HPTCJ reports the following FY2023 consumption values, in
thousand kcal per household per year.

| Fuel | Space heating | Water heating |
|---|---:|---:|
| Electricity | 635 | 231 |
| City gas | 244 | 964 |
| LPG | 73 | 453 |
| Kerosene | 882 | 283 |

Total household final energy consumption is approximately
7,280 thousand kcal per year.

The corresponding fuel shares are 53.0% electricity,
20.1% city gas, 10.5% LPG and 16.0% kerosene.

LPG and kerosene are aggregated under oil, consistently
with the UNSD fuel mapping.

The heating shares are calculated as follows:

    electricity_space = 635 / (7280 * 0.530)
    electricity_water = 231 / (7280 * 0.530)

    gas_space = 244 / (7280 * 0.201)
    gas_water = 964 / (7280 * 0.201)

    oil_space = (73 + 882) / (7280 * (0.105 + 0.160))
    oil_water = (453 + 283) / (7280 * (0.105 + 0.160))

For biomass, the previous heating allocation of 75% is retained
and distributed using the historical fossil-fuel space-to-water
heating ratio of 0.4136:

    biomass_space = 0.75 * 0.4136
    biomass_water = 0.75 * (1 - 0.4136)

The biomass allocation is a modelling assumption rather than
a directly observed end-use distribution.

## Services heating shares

HPTCJ reports FY2023 final energy intensities in thousand
kcal per square metre of floor area.

| Fuel | Space heating | Water heating |
|---|---:|---:|
| Electricity | 4.7 | 2.0 |
| Gas, including LPG | 7.1 | 11.2 |
| Oil | 12.8 | 7.6 |
| Coal | 2.3 | 0.0 |
| Heat | 0.6 | 1.0 |
| Total | 27.5 | 21.8 |

Space heating accounts for 13.7% of total services final
energy consumption in the HPTCJ reference.

The UNSD-based calibration uses the following FY2023 totals:

| Fuel | Final energy (TWh) |
|---|---:|
| Electricity | 288.2835 |
| Gas | 98.5998 |
| Oil | 89.7059 |
| Heat | 0.7668 |
| Total used for scaling | 477.3560 |

Oil comprises gas oil and diesel, kerosene, LPG, kerosene-type jet fuel
and fuel oil. Heat comprises purchased heat and direct geothermal and
solar thermal heat. Fuelwood and industrial waste are reported
separately as biomass and waste.

LPG consumption, already included in the oil total, amounts
to 10.3773 TWh (790.35 kt at 0.01313 TWh/kt).

The scaling factor and gas allocation are:

    scale = 477.3560 * 0.137 / 27.5
    gas_fraction = 98.5998 / (98.5998 + 10.3773)

HPTCJ gas intensities include both city gas and LPG.
They are therefore redistributed between the model gas
and oil categories:

    electricity_space = 4.7 * scale / 288.2835
    electricity_water = 2.0 * scale / 288.2835

    gas_space = 7.1 * gas_fraction * scale / 98.5998
    gas_water = 11.2 * gas_fraction * scale / 98.5998

    oil_space = (
        12.8 + 7.1 * (1 - gas_fraction)
    ) * scale / 89.7059

    oil_water = (
        7.6 + 11.2 * (1 - gas_fraction)
    ) * scale / 89.7059

Services coal (about 1.4 TWh of coke oven coke) is added to
services electricity when `sector.coal.shift_to_elec` is enabled,
as in the Japan scenarios, and therefore receives the electricity
end-use shares.

Services biomass heating shares are set to zero as a provisional
modelling assumption. UNSD reports 13.8 TWh of fuelwood in services.
The MAFF woody biomass survey covers facilities that operate woody
biomass boilers and records about 0.6 TWh of wood used by commercial
and public facilities, almost all for hot water and space heating.
The two statistics differ in coverage: UNSD includes all fuelwood
attributed to the sector, including uses and users outside the MAFF
survey, while MAFF excludes facilities without boilers and households.
The difference therefore does not show that services biomass heating
is zero.

Allocating the MAFF quantity to heating while preserving the UNSD
total (shares of 0.6 / 13.8, split by the residential space-to-water
ratio) increases 2023 useful heat by about 0.5 TWh and reduces the
non-heating services biomass load by 0.6 TWh. Applying the residential
allocation of 75% to the whole UNSD quantity gives an upper bound of
about 8.5 TWh of additional useful heat.

## Conversion to useful heat

The effective electrical heating efficiency accounts for
the combination of heat pumps and resistive heating.

The MOE FY2023 survey reports the share of households by most-used
heating device. For electric space heating:

| Technology | Share (%) |
|---|---:|
| Electric air conditioning | 39.4 |
| Electric stoves | 7.2 |
| Electric carpets and kotatsu | 16.4 |
| Electric storage heaters | 0.7 |
| Electric floor heating | 0.8 |

For electric water heating:

| Technology | Share (%) |
|---|---:|
| Heat pump water heaters | 16.8 |
| Conventional electric water heaters | 7.6 |

The heat pump fractions among electric heating technologies
are calculated as:

    hp_space = 39.4 / (39.4 + 7.2 + 16.4 + 0.7 + 0.8)
    hp_water = 16.8 / (16.8 + 7.6)

Each household is counted once, by its main device. The fractions
are used as shares of heat delivered, and the effective electrical
heating efficiency is calculated as a weighted harmonic mean:

    efficiency = 1 / (
        hp_fraction / heat_pump_cop
        + (1 - hp_fraction) / resistive_efficiency
    )

This treats every household as delivering the same annual useful heat,
whatever its main device. Equipment ratings, utilisation and the
heating service provided differ between devices (a kotatsu heats a
person, an air conditioner a room), so this is a major source of
uncertainty. Allocating electricity by the ANRE winter split instead
changes 2023 useful heat by more than the revision of the efficiencies
(see [Calibration uncertainty](#calibration-uncertainty)). The approximation is
kept because no annual energy-based split of heating electricity by
device is available.

The calibration adopts the following seasonal conversion
efficiencies and coefficients of performance. Sources are listed in
[japan-heating-reference-data.md](japan-heating-reference-data.md).

| Technology | Space heating | Water heating | Basis |
|---|---:|---:|---|
| Heat pump (COP) | 2.8 | 2.5 | Annual room air conditioner COP 2.8–3.6; EcoCute rated 3.25, measured system COP about 2.0 |
| Resistive heating | 1.0 | 0.76 | Direct room heaters; storage water heaters with standing losses |
| Gas, residential and services | 0.85 | 0.78 | Gross calorific value, consistent with UNSD natural gas in terajoules |
| Oil, residential | 0.95 | 0.86 | Net calorific value; open-flue kerosene heaters, FF heaters and water heaters |
| Oil, services | 0.86 | 0.86 | Net calorific value; boilers and water heaters |
| Biomass | 0.82 | 0.82 | Representative boiler efficiency |

Gas space heating combines FF heaters (0.82) and open-flue fan heaters.
Water heating uses the energy-code default seasonal efficiencies for
heaters of unspecified type: 0.782 for gas, including LPG, and 0.813 for
kerosene, both on a gross basis. For oil, these are converted to a net
basis with net-to-gross ratios of 0.914 (LPG) and 0.937 (kerosene),
consistently with the net conversion factors applied to UNSD oil
products, and weighted by HPTCJ water heating consumption
(LPG 453, kerosene 283 thousand kcal per household):

    oil_water_efficiency = (
        453 * 0.782 / 0.914 + 283 * 0.813 / 0.937
    ) / (453 + 283)

This gives:

    electricity_space_efficiency = 1.646608
    electricity_water_efficiency = 1.459330

The same effective electrical efficiencies are applied to residential
and services heating due to the lack of a separate services
technology distribution.

### Calorific basis

| Quantity | Basis | Reference |
|---|---|---|
| UNSD natural gas, in terajoules | Gross calorific value | [UNSD Energy Statistics Yearbook 2023, units and conversion factors](https://unstats.un.org/unsd/energystats/pubs/yearbook/2023/07umc.pdf): UNSD applies 0.9 to obtain a net basis |
| UNSD oil products, in kilotonnes | Net, converted with UNSD default net calorific values | `get_conv_factors` in `scripts/_helpers.py` |
| Gas CO2 intensity, 0.198 tCO2/MWh | Net (50 GJ/t methane) | Technology cost data |
| Decentral gas and biomass boiler efficiencies, 0.97 and 0.82 | Net, annual average | Technology cost data (Danish Energy Agency) |
| Gas fuel price | Gross (price per MMBtu) | Technology cost data |

The useful heat reconstruction is consistent with the UNSD quantities:
gas efficiencies are on a gross basis and oil efficiencies on a net
basis. Elsewhere, UNSD gas consumption in terajoules is converted
directly to MWh and combined with the net CO2 intensity. Emissions from
gas consumed by final demand are therefore overstated by about 11%
(about 6.8 MtCO2 for the 342 TWh of FY2023 final natural gas
consumption), and new-build gas boilers in future scenarios (0.97 net,
about 0.87 gross) are more efficient than their gross fuel input
implies. This applies to all countries using UNSD statistics and is not
corrected in the Japan calibration.

## Calibration parameters

The resulting parameters are stored in
`data/demand/heat_end_use_shares.csv`.

| Sector | Fuel | Space share | Water share | Space efficiency | Water efficiency |
|---|---|---:|---:|---:|---:|
| Residential | Electricity | 0.164576 | 0.059869 | 1.646608 | 1.459330 |
| Residential | Gas | 0.166749 | 0.658794 | 0.85 | 0.78 |
| Residential | Oil | 0.495024 | 0.381505 | 0.95 | 0.860226 |
| Residential | Biomass | 0.310200 | 0.439800 | 0.82 | 0.82 |
| Services | Electricity | 0.038771 | 0.016498 | 1.646608 | 1.459330 |
| Services | Gas | 0.154936 | 0.244407 | 0.85 | 0.78 |
| Services | Oil | 0.357251 | 0.229749 | 0.86 | 0.86 |
| Services | Biomass | 0.000000 | 0.000000 | 0.82 | 0.82 |

The CSV retains the full numerical precision.

## Model implementation

### Final energy allocation

For each sector and fuel, projected final energy consumption
is divided into space heating, water heating and other uses:

    final_space = final_total * space_share
    final_water = final_total * water_share
    final_other = final_total - final_space - final_water

Useful heat demand is calculated as:

    useful_space = final_space * space_efficiency
    useful_water = final_water * water_efficiency

Direct electricity and fuel loads retain only the non-heating
portion of final energy consumption when heat is enabled.

## Limitations

- FY2023 end-use shares and efficiencies are retained for future demand projections.
- Fiscal-year reference data are applied to calendar-year simulations.
- Most-used device shares approximate, but do not measure, useful heat production shares.
- Residential electrical heating efficiencies are also applied to services.
- Biomass heating allocations are provisional modelling assumptions.
- UNSD natural gas uses a gross calorific basis, while gas CO2 intensities and technology efficiencies use a net basis.
- Seasonal reconstruction COPs may differ from temperature-dependent dispatch COPs.

## Calibration uncertainty

Varying each efficiency
across its sourced range (space heating COP 2.3–3.6, water heating COP
2.0–3.25, gas water heating 0.70–0.84, other efficiencies by up to
±0.06) gives a 2023 range of 329–378 TWh. The space heating COP and the
gas water heating efficiency have the largest individual effects
(about ±7 TWh each).

The most-used device shares imply that heat pumps consume about 36% of
electric space heating input. ANRE winter guidance attributes 52–69% of
household heating electricity to air conditioners, based on an earlier
survey of a single winter day. Using that split with an arithmetic mean
would increase 2023 useful heat by 15–31 TWh.

## Purchased heat and direct renewable heat

Set `sector.district_heating.use_purchased_heat: true` together
with `sector.heat_end_use_shares` to distinguish purchased heat
from direct geothermal and solar thermal heat using UNSD commodity data.

Purchased heat is allocated to central heating buses. Distribution
losses are added only to central heating demand. The remaining useful
heat demand is allocated to decentral heating systems.

Direct geothermal heat is represented by fixed generators with
prescribed dispatch profiles. Direct solar thermal heat remains part
of useful heat demand and can be supplied by solar thermal collectors.

National heat source shares are applied to both space and water
heating and distributed spatially using the heating demand profiles.
This is an approximation rather than observed plant-level production.

Countries without heat end-use calibration retain the legacy district
heating allocation. The option is disabled by default.

## Historical heating fuel mix

Enable `sector.enforce_historical_heat_fuel_mix` together with
heat end-use reconstruction and purchased heat separation.

Annual constraints are applied separately to each calibrated
country and to residential and services decentral heating:

- Electricity input to heat pumps and resistive heaters.
- Gas input to gas boilers.
- Oil input to oil boilers.
- Biomass input to biomass boilers.
- Direct solar thermal generation.

Annual energy is calculated using generator snapshot weights.
Standard and leap-year annual horizons are supported.

The corresponding heating technologies must be enabled when
their historical targets are positive. Exogenous space heating
demand reductions must be disabled.

For decentral gas, oil and biomass boilers, historical efficiencies are aligned with the useful-to-final heating energy ratio for each calibrated country and sector. Nominal input capacities and their bounds are rescaled inversely with the efficiency, while input-based capacity costs are rescaled proportionally. This preserves thermal capacities and investment costs per unit of thermal capacity.

The alignment applies only when historical heating fuel constraints are enabled. Heat pumps retain their time-dependent performance profiles, and prospective scenarios without historical constraints retain the technology data efficiencies.

The constraints calibrate annual energy consumption rather
than installed heating capacity or individual technology shares.
Central heating production is not constrained by these targets.

The option is disabled by default.
