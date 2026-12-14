<!--
SPDX-FileCopyrightText: PyPSA-Earth and PyPSA-Eur Authors

SPDX-License-Identifier: CC-BY-4.0
-->

# Industrial fuel identities and secondary-fuel flows

Industrial final energy demand currently aggregates coke, coke oven gas and blast furnace gas into coal, and petroleum coke into oil. These commodities have different physical properties and supply chains. Preserving their identity is necessary to model their production, trade, use and carbon flows without treating secondary fuels as unconstrained primary resources.

The existing `build_base_industry_totals` rule additionally produces three files in its demand output directory:

- `industrial_demand_by_commodity_{planning_horizons}.csv`: country, industrial subsector, aggregated model carrier, original commodity label and SIEC code (when available), actual observation year, and final energy demand in MWh. The observations are the same as those used for the aggregated industrial demand. The `other_industries` setting applies to both outputs; a previously ineffective exclusion of unspecified industries is corrected. Legacy observations have no SIEC code; missing values are retained.
- `secondary_fuel_flows_{planning_horizons}.csv`: reported national energy flows for secondary coal products, manufactured gases and petroleum coke, and all observed inputs to coke ovens (081) and blast furnaces (084). Normalized reported quantities and units are retained alongside converted energy in MWh. Only observations from the configured base year are selected for these flows, even if a year-gap policy is enabled for final demand. With the legacy source this file has headers only.

- `secondary_fuel_balance_{planning_horizons}.csv`: a diagnostic per secondary commodity and country, using the reported total supply (GA), net transfers (07) and top-level transformation, own use, losses, non-energy use and final energy use. Detailed child transactions are not summed again. Absent transaction columns remain missing. The residual is supply plus reported transfers minus reported uses; it is missing when supply, all uses or any relevant conversion is missing. A nonzero residual may reflect incomplete data or approximate calorific values and must not be used as extra supply, a process loss or an inferred conversion efficiency.

The flow table retains UNSD transaction codes, including aggregate and detailed transactions. These are alternative levels of detail, not additive observations: for example, transformation (08) includes electricity and heat production (088), which itself includes main activity producers and autoproducers. Production (01), imports (03), exports (04), stock changes (06), own use (09), non-energy use (11) and final energy consumption (12) remain distinct. The original reported signs are retained. Missing observations or energy conversion factors are not treated as zero.

UNSD reports production of manufactured gases separately from their consumption in transformation. A production total does not establish the output of a particular industrial installation, nor its carbon balance. Do not infer a production route, a conversion efficiency or unrestricted availability from this table alone.

This is the data foundation for a subsequent physical representation of secondary fuels and joint industrial production; the existing aggregated demand and optimization network are unchanged. No emission factors are calibrated to EDGAR.

For the eventual network representation, process carbon balances must account for carbon transferred in coke, gas and other products, and reconcile these transfers with separately reported IPPU emissions. A secondary-fuel supply residual is not a carbon balance.

References:

- [IPCC 2006 Guidelines, Volume 3, Chapter 4: Metal Industry Emissions](https://www.ipcc-nggip.iges.or.jp/public/2006gl/pdf/3_Volume3/V3_4_Ch4_Metal_Industry.pdf).

- [UNSD International Recommendations for Energy Statistics (IRES)](https://unstats.un.org/unsd/energystats/methodology/documents/IRES-web.pdf), chapter 8: energy balances.
- [PyPSA-Eur industrial modelling](https://pypsa-eur.readthedocs.io/en/stable/design/industry/), for comparison with production-based industrial modelling.
