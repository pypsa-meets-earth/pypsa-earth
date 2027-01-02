<!--
SPDX-FileCopyrightText: PyPSA-Earth Authors
SPDX-License-Identifier: CC-BY-4.0
-->

# Biomass transport costs

Country- and year-specific observations are provided in
`data/biomass/transport_costs.csv`.

## Methodology

Original observations retain their units, monetary reference year,
bibliographic source and conversion assumptions.

Mass-based costs are converted using the corresponding lower heating
value. Trip-based costs additionally account for payload and distance.

Costs are converted to EUR using annual exchange rates for the source
monetary year, adjusted for inflation to the technology-data reference
year, and converted to the configured model output currency.

Linear interpolation is applied between available observation years.
Outside the observed period, the nearest available harmonised value
is retained without extrapolating real cost trends.

## Fallback hierarchy

1. Country-specific observations.
2. Existing country-specific legacy costs.
3. `sector.biomass_transport_default_cost`.

Legacy costs without an identifiable monetary year are assumed to
already be expressed in reference-year EUR.

## Sources and attribution

- Europe: Ruiz Castello et al. (2015), JRC-EU-TIMES, Annex 9.
  https://doi.org/10.2790/39014.
  Inherited PyPSA-Eur/Earth estimates; CC BY 4.0.
  The 2012 monetary reference is an assumption based on the labour
  cost inputs.
- Australia: Pearman (2018).
  https://doi.org/10.1080/14488388.2018.1471783.
- Brazil: Cervi et al. (2021), citing Jonker (2017).
  https://doi.org/10.1002/bbb.2161.
- India: Kurinji and Kumar (2021), CEEW, Punjab case study.
  https://www.ceew.in/publications/ex-situ-crop-residue-management-scalable-solution-for-paddy-stubble-burning.
- USA: RAND/NETL (2011), Appendix D, citing Solomon (2010).
  https://www.netl.doe.gov/projects/files/FY11_NearTermOpportunitiesforIntegratingBiomassintotheUSElectricitySupply_080111.pdf.
- Japan: MLIT Notice 209 (2024).
  https://wwwtb.mlit.go.jp/kinki/content/000339673.pdf.
  Adapted from official regional freight tariffs under the Public
  Data License 1.0. The national average is a derived modelling
  assumption, not an official national biomass transport tariff.
  Terms: https://www.mlit.go.jp/page/kanbo01_hy_003776.html.

Individual numerical observations are extracted from the cited
publications; their original tables and copyrighted text are not
redistributed.

Inflation rates are retrieved directly from the Eurostat workbook
distributed with the release selected by `costs.technology_data_version`.
The EEA inflation series is retrieved from the corresponding workbook filename, including releases v0.12.0 and v0.13.0.

The workbook is stored in a version-specific directory to avoid reusing
data from a different release. No separate inflation dataset is maintained.

The monetary reference year follows `TECH_DATA_REFERENCE_YEAR` in
PyPSA-Earth, currently 2025. Older technology-data releases may use
a different monetary reference year.
Source: Eurostat, European Union.
https://ec.europa.eu/eurostat/help/copyright-notice.

## Limitations

The observations represent different biomass types, payloads,
transport distances and operating conditions. Monetary harmonisation
does not eliminate these methodological differences.

The European inflation index provides a common monetary adjustment,
rather than country-specific transport price escalation.

Geographic transport corridors are proxies for connectivity rather than verified road or freight routes. Sea crossings are possible, but mode-specific maritime and railway costs are not represented. In particular, the Japanese MLIT truck tariffs exclude ferry charges, so transport costs across sea crossings may be underestimated.
