<!--
SPDX-FileCopyrightText: PyPSA-Earth and PyPSA-Eur Authors

SPDX-License-Identifier: CC-BY-4.0
-->

# Japan heating and cooling reference data

Sourced reference values for representing residential and services heating
and cooling demand in Japan. Values refer to FY2023 unless stated otherwise.

## Heating technology performance

Observed values as reported by each source. The values adopted in the
model are listed in [heat-end-use-shares.md](heat-end-use-shares.md).
Source keys refer to [Sources](#sources).

| Parameter | Observed value | Type | Source |
|---|---|---|---|
| Room air conditioner, annual COP | 3.3 (Niigata) to 3.6 (Tokyo), heating and cooling; 2.8–3.1 in well-insulated homes; catalogue APF 4.9 | Simulated from laboratory COP maps | [SHASE2014] |
| Heat pump water heater (EcoCute) | 3.25 shipment-weighted average (FY2017), 3.41 target (FY2025) | Rated, JIS annual efficiency | [TopRunner], cited in [Tokyo2025] |
| Heat pump water heater (EcoCute), by category | 2.7 (cold-climate models) to 3.5 | Rated targets | [Tokyo2025] |
| Heat pump water heater (EcoCute), field | Heat pump unit 2.60 (2.35–2.87); system including tank 1.96 (1.67–2.33), 2008 models | Measured | [Kyuto2010] |
| Electric room heaters | About 1.0 | Direct conversion | Physical |
| Electric storage water heater | 0.73–0.79 | Derived from the energy-code standing-loss model (about 3.8 kWh/day) | [BRI7-5] |
| Gas water heater, including LPG | 0.704 conventional, 0.836 condensing; 0.782 for unspecified type | Seasonal (JIS mode efficiency), gross | [BRI7-1] |
| Kerosene water heater | 0.779 conventional, 0.819 condensing; 0.813 for unspecified type | Seasonal (JIS mode efficiency), gross | [BRI7-1] |
| Kerosene / gas FF space heater | 0.86 / 0.82 | Rated, Top Runner targets | [Stove2021] |
| Commercial once-through boiler | Up to 0.98 | Rated, net, best available | [MOE-FS] |

Japanese statistics and equipment ratings mostly use gross calorific value
(HHV). Net to gross ratios: city gas 0.902, kerosene 0.937, fuel oil A 0.941,
LPG 0.914 [MOE-CV]. UNSD reports natural gas in terajoules on a gross basis
[UNSD-EYB], while the model converts UNSD oil products with net calorific
values, so efficiencies applied to oil must be converted to a net basis.

## Household heating consumption by fuel

Thousand kcal per household, FY2023 [HPTCJ2024], section 7, from the EDMC
Handbook 2025.

| Use | Electricity | Solar thermal | Coal etc. | City gas | LPG | Kerosene | Total |
|---|---:|---:|---:|---:|---:|---:|---:|
| Space heating | 635 | 0 | 3 | 244 | 73 | 882 | 1,837 |
| Water heating | 231 | 19 | 4 | 964 | 453 | 283 | 1,954 |

"Coal etc." covers coal, briquettes, firewood, charcoal, heat and other.

Total household consumption is 7,280 thousand kcal: electricity 53.0%, city
gas 20.1%, LPG 10.5%, kerosene 16.0%, other 0.4%. End-use shares: space heating
25.2%, water heating 26.8%, cooling 4.2%, cooking 9.5%, lighting and appliances
34.2% [METI-EDU], based on the EDMC Handbook.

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
[MOE2023], figure 2-45, not ownership or energy shares.

ANRE winter energy-saving guidance [ANRE] splits household electricity use on a
winter day as follows: heating 32.7%, of which air conditioners 17.0%,
electric stoves 3.8%, kotatsu 2.1%, electric carpets 1.8% and other 8.0%.
Air conditioners therefore account for 52–69% of heating electricity,
depending on the allocation of "other". The split is based on an earlier
survey and excludes all-electric homes. The primary ANRE document could
not be accessed; the split is taken from a secondary report.

## Cooling

| Sector | Value | Source |
|---|---|---|
| Services | 31.0 thousand kcal/m2 (electricity 16.3, gas 13.2, heat 1.5); 15.5% of services final energy | [HPTCJ2024], section 8 |
| Residential | 4.2% of household final energy, all electricity | [HPTCJ2024], section 7 |

## Data gaps in UNSD

| Item | UNSD 2023 | Independent source |
|---|---|---|
| Services fuelwood | 5.42 million m3 (about 13.8 TWh) | About 0.6 TWh of wood in commercial and public services, almost all for hot water and space heating; facilities with woody biomass boilers only [MAFF2023] |
| Services purchased heat | 0 | 2.6 TWh heat and 3.9 TWh cooling sold by heat supply companies [HPTCJ2024], section 16 |

## Sources

| Key | Reference | Location | Access |
|---|---|---|---|
| ANRE | ANRE, winter energy-saving and power-saving menu (冬季の省エネ・節電メニュー) | Household electricity use on a winter day | Primary document not accessible; values from [Weathernews, December 2025](https://weathernews.jp/news/202512/150206/) |
| BRI7-1 | BRI, technical information on the energy performance of houses, chapter 7, section 1, hot water supply, Ver. 28, December 2024 ([PDF](https://www.kenken.go.jp/becc/documents/house/7-1_241202_v28.pdf)) | Table B.1, p. 7-1-23; appendix C, p. 7-1-28; appendix D, p. 7-1-35 | Free |
| BRI7-5 | BRI, technical information on the energy performance of houses, chapter 7, section 5, electric water heaters, Ver. 29, April 2025 ([PDF](https://www.kenken.go.jp/becc/documents/house/7-5_250401_v29.pdf)) | Equation 1, table 3 | Free |
| HPTCJ2024 | HPTCJ, Heat Pump & Thermal Storage System Data Book 2024 ([PDF](https://www.hptcj.or.jp/download/assets/pdf/DataBook_2024.pdf)) | Section 7, PDF p. 12; section 8, PDF p. 13; section 16 | Free download; reprinting requires permission ([terms](https://www.hptcj.or.jp/policy/)) |
| Kyuto2010 | Council of Nine Prefectures and Cities (九都県市), comparison survey of household water heating equipment, September 2010 ([PDF](http://tokenshi-kankyo.jp/images/report_pdf/report3-1.pdf)) | p. 9, notes 11–12, citing the original field studies | Free |
| MAFF2023 | MAFF, survey on woody biomass energy use, 2023 ([PDF](https://www.maff.go.jp/j/tokei/kouhyou/mokusitu_biomass/pdf/biomass_25.pdf); [e-Stat tables](https://www.e-stat.go.jp/stat-search/files?page=1&layout=datalist&lid=000001448843)) | Tables 1-2 (use by industry) and 1-4 (boilers by heat use) | Free |
| METI-EDU | METI, energy education teaching material ([PDF](https://energy-kyoiku.meti.go.jp/wp-content/themes/energy/assets/pdf/teaching-materials/downloads/type-orange/k2/chu_seito_link.pdf)) | Household energy consumption by fuel and end use | Free |
| MOE2023 | MOE, survey on CO2 emissions from households, FY2023, reference edition, final values ([PDF](https://www.env.go.jp/content/000441262.pdf); [web summary](https://www.env.go.jp/earth/ondanka/kateico2tokei/energy/detail/05/)) | Figure 2-45, p. 68 (most-used heating device) | Free; Public Data License 1.0 |
| MOE-CV | MOE, reference conversion factors for the GHG accounting guideline ([PDF](https://www.env.go.jp/earth/ondanka/gel/ghg-guideline/search/pdf/sankou.pdf)) | Gross and net calorific values by fuel | Free |
| MOE-FS | MOE, decarbonisation measure fact sheets ([01_255](https://www.env.go.jp/earth/ondanka/gel/ghg-guideline/search/pdf/01_255.pdf), [01_156](https://www.env.go.jp/earth/ondanka/gel/ghg-guideline/search/pdf/01_156.pdf)) | p. 1 of each | Free |
| SHASE2014 | Akabayashi laboratory (Niigata University), annual COP of room air conditioners, Proceedings of the SHASE Annual Meeting 2014, vol. 2, paper 233 ([J-STAGE](https://www.jstage.jst.go.jp/article/shasetaikai/2014.2/0/2014.2_233/_pdf/-char/ja)) | Whole paper | Free |
| Stove2021 | METI/ANRE, energy efficiency catalogue, space heaters, 2021 ([PDF](https://seihinjyoho.go.jp/frontguide/pdf/guide_stove.pdf)) | pp. 2–3 | Free |
| Tokyo2025 | Tokyo Metropolitan Government, heat pump water heater subsidy guide, April 2025 ([PDF](https://www.kankyo.metro.tokyo.lg.jp/documents/d/kankyo/2025-04-17-140226-478)) | Category efficiency table | Free |
| TopRunner | METI, Top Runner working group on air conditioners and electric water heaters, report of 3 March 2021 | Shipment-weighted EcoCute efficiency | Primary document not accessible; values as cited in secondary sources |
| UNSD-EYB | UNSD, Energy Statistics Yearbook 2023, units and conversion factors ([PDF](https://unstats.un.org/unsd/energystats/pubs/yearbook/2023/07umc.pdf)) | Natural gas calorific basis | Free |
