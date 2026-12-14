<!--
SPDX-FileCopyrightText: 2026 Open Energy Transition gGmbH
SPDX-License-Identifier: CC-BY-4.0
-->

# CO2 sector policy

Country-, sector-, and subsector-specific CO2 limits can be configured through
the file referenced by:

```yaml
co2:
  sector_policy:
    policy_file: "configs/policy/co2_sector_limits.csv"
```

The policy is applied when a `Co2L` option is active.

The CSV format is:

```text
year,country,sector,subsector,limit_tco2_per_year
```

The fields have the following semantics:

- `year`: planning horizon to which the limit applies.
- `country`: uppercase country code, for example `US`.
- `sector`: emitting sector.
- `subsector`: optional emitting subsector. Leave blank for an aggregate sector limit.
- `limit_tco2_per_year`: annual CO2 limit in tonnes. Use `inf` to explicitly disable a limit.

A blank `subsector` applies to all subsectors within the selected sector.
A populated `subsector` applies only to that exact subsector. Aggregate sector
and subsector-specific limits may coexist.

Rows for other planning horizons are ignored. If no row exists for a
country/sector combination, no additional sector-specific CO2 constraint is
applied.

Supported sector classifications include:

- `power_and_heat_generation`: `power`, `heat`, `chp`
- `agriculture`
- `residential`
- `services`
- `industry`
- `industry_process_emissions`
- `transport`: `road_transport`, `non_road_rail`, `non_road_aviation`, `non_road_shipping`
- `hydrogen`: `grid_h2`, `green_h2`, `grey_h2`, `blue_h2`
- `fuel_supply`: `biogas_upgrading`
- `carbon_management`: `direct_air_capture`, `co2_release_to_atmosphere`

The default `co2_sector_limits.csv` is intentionally header-only.
`co2_sector_limits.example.csv` provides an example policy.

For multi-country models, emitting components must be attributable to a
country. Ambiguous direct-emitting components are not assigned arbitrarily;
the solver raises an error if such a component is covered by an active policy.

Atmospheric Link flows are counted with their signed, snapshot-dependent
conversion factors, including CO2 uptake at an input port. Atmospheric
Loads use their component sign. These flows are integrated using storage
snapshot weights, consistently with the atmospheric CO2 Store; the annual
policy limit is scaled by the objective-weighted model duration, as for the
global CO2 limit. Only active components are included.

Direct emissions from tagged electricity Generators use the same carrier
emission factors, efficiencies and generator snapshot weights as PyPSA's
global primary-energy constraint. Fuel supply Generators are not classified
as electricity production.

The policy covers tagged atmospheric Links and Loads and direct electricity
Generator emissions, not every term of the global primary-energy constraint.
Carbon-management and biogas-upgrading flows have separate sector tags:
their negative emissions do not offset another sector's policy limit.
Venting from a shared CO2 bus is not assigned to a country arbitrarily.
A country-specific carbon-management policy raises an error if its relevant
flows have unresolved country metadata. These tags identify model activities,
not an inventory-specific IPCC classification.
