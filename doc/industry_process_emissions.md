<!--
SPDX-FileCopyrightText: PyPSA-Earth Authors
SPDX-License-Identifier: CC-BY-4.0
-->

# Industrial process emissions

## Available methods

The `sector.industry_process_emissions.method` option supports:

- `legacy`: capacity-based estimates using generic emission factors.
  This remains the default for backward compatibility.
- `edgar`: inventory-based estimates using EDGAR fossil CO2 emissions.
- `national`: country-specific inventory data supplied through a CSV file.

## Methodology

Inventory-based methods cover IPCC categories 2.A, 2.B and 2.C for industrial process emissions, and category 2.D for non-energy product use. Emissions are expressed in tCO2/year.

Historical emissions are aligned with the demand base year and
projected using existing industry-specific CAGR assumptions.
This assumes constant emission intensity and uses demand growth
as a proxy for production growth.

EDGAR metal emissions are allocated using legacy emission estimates
as weights. National inventories support direct disaggregation.

## Non-energy product use (IPCC 2.D)

IPCC 2.D covers emissions from the use of non-energy products such as lubricants and paraffin waxes. It is not a measure of total feedstock consumption. See the [2006 IPCC Guidelines, Volume 3, Chapter 5](https://www.ipcc-nggip.iges.or.jp/guidelines/2006gl/vol3).

These emissions are kept separate from industrial process emissions in a national table, with the original inventory year. They are added as direct atmospheric Loads, not as flows through capture-eligible industrial process buses. No additional feedstock demand or combustion emissions are inferred from the inventory. The reported annual emissions are held constant in future horizons because no product-specific demand or emissions projection is available. The legacy and custom industry demand paths remain unchanged.

For national inventories, include an explicit aggregate `2.D` row, including a reported zero where appropriate. EDGAR uses the reported category total or its non-overlapping components. Missing category totals are flagged with a warning and retained as missing in the intermediate table; no estimate is added to the network. The Loads are tagged as `industry_process_emissions/non_energy_product_use` for country and sector accounting.

## National inventory input

Required columns:

- country_iso3
- reference_year
- ipcc_code
- emissions_tco2
- source

Parent and child categories are reconciled without double counting.

## Explicit ammonia modelling

Inventory-based methods require a reconciliation dataset when
explicit ammonia modelling is enabled.

Required columns:

- country_iso3
- base_year
- method
- carrier
- value
- source

Values represent MWh/year for energy inputs and tCO2/year for
process emissions already included in the chemical industry baseline.

## Limitations

- UNSD and IPCC accounting boundaries may differ.
- Residual overlaps between fuel and process emissions remain possible.
- Categories outside IPCC 2.A-2.D are not included.
- Ammonia reconciliation has been tested with synthetic data only.
- EDGAR 2026 workbook compatibility remains to be verified.
- Preprocessing tests passed; solved-network validation is pending.


## Data source

European Commission, Joint Research Centre, EDGAR v6.0:
https://edgar.jrc.ec.europa.eu/dataset_ghg60

National inventory and ammonia reconciliation inputs must be
provided by the user with appropriate source attribution.
