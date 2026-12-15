<!--
SPDX-FileCopyrightText: 2026 Open Energy Transition gGmbH
SPDX-License-Identifier: CC-BY-4.0
-->

# CO2 sector policy

Country-, sector-, and subsector-specific CO2 limits can be configured through the file referenced by:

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

A blank `subsector` applies to all subsectors within the selected sector. A populated `subsector` applies only to that exact subsector. Aggregate sector and subsector-specific limits may coexist.

Rows for other planning horizons are ignored. If no row exists for a country/sector combination, no additional sector-specific CO2 constraint is applied.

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

The default `co2_sector_limits.csv` is intentionally header-only. `co2_sector_limits.example.csv` provides an example policy.

For multi-country models, emitting components must be attributable to a country. Ambiguous direct-emitting components are not assigned arbitrarily; the solver raises an error if such a component is covered by an active policy.

Atmospheric Link flows are counted with their signed, snapshot-dependent conversion factors, including CO2 uptake at an input port. Atmospheric Loads use their component sign. These flows are integrated using storage snapshot weights, consistently with the atmospheric CO2 Store; the annual policy limit is scaled by the objective-weighted model duration, as for the global CO2 limit. Only active components are included.

Direct emissions from tagged electricity Generators use the same carrier emission factors, efficiencies and generator snapshot weights as PyPSA's global primary-energy constraint. Fuel supply Generators are not classified as electricity production.

The policy covers tagged atmospheric Links and Loads and direct electricity Generator emissions, not every term of the global primary-energy constraint. Carbon-management and biogas-upgrading flows have separate sector tags: their negative emissions do not offset another sector's policy limit. Venting from a shared CO2 bus is not assigned to a country arbitrarily. A country-specific carbon-management policy raises an error if its relevant flows have unresolved country metadata. These tags identify model activities, not an inventory-specific IPCC classification.

### Carbon capture and shared CO2 pools

Sector limits account for direct atmospheric emissions at the emitting component. CO2 transferred to a captured-carbon bus is not itself an atmospheric emission. However, the shared CO2 commodity network does not track the original sector of captured CO2. Allowing direct re-release from that network could therefore circumvent a finite producer-sector limit.

As a conservative safeguard, when a finite policy covers a capture asset, direct CO2 re-release is prevented in all captured-carbon pools connected to that asset (including via CO2 pipelines). This also affects other sources sharing those pools. It does not affect disconnected pools, scenarios without finite relevant policies, or CO2 transport, utilisation and storage. This restriction is not a permanent-sequestration certificate or an attribution of captured CO2 to its source. Emissions from subsequent fuel use are accounted for at the emitting component.

Finite policy entries with no matching component metadata raise an error, rather than being silently ignored. Matching components with zero or no active emissions do not require a constraint.

### CO2 storage and utilisation

Capture technologies and DAC deliver CO2 to the `co2 captured` commodity bus. CO2 pipelines, Fischer-Tropsch, methanation and HELMETH exchange CO2 with that bus, not with geological stocks.

The `CO2 sequestration` Link transfers CO2 irreversibly to the `co2 stored` bus and Store. Geological stock cannot be withdrawn. The annual sequestration potential in MtCO2/a limits new geological inventory, scaled to the modelled duration; the existing sequestration cost applies to geological Store capacity, not to the captured CO2 pool. This does not model a cumulative multi-horizon geological resource.

Direct re-release from the captured pool remains available, subject to the sector-policy safeguard described above. Capture, utilisation and permanent sequestration are distinct flows. The network does not track fossil, biogenic and atmospheric provenance.

Existing solved networks retain their original CO2 bus semantics. Rebuild sector prenetworks before applying the new topology.
