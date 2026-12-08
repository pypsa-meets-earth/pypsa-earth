# Nigeria four-horizon model

Use the existing PyPSA-Earth environment with Gurobi and run the commands from the repository root. The model solves each horizon independently using cached 2024 weather. The 2024 case is fixed-capacity historical dispatch.

## Repository layout

| Location | Contents |
|---|---|
| `configs/nigeria_model/` | Authoritative assumptions, approved case matrix and frozen preliminary case map. |
| `data/nigeria_four_horizon/` and `data/nigeria_study/final_v1/` | Fleet, historical observations, cost assumptions, projections and cache provenance. |
| `Snakefile.nigeria`, `scripts/` and `analysis/nigeria_four_horizon/analyze.py` | Scenario workflow, shared solver, verification and reporting code. |
| `analysis/Nigeria_WACC_Final_Results.ipynb` | Analysis of the verified authoritative outputs. |
| `networks/`, `resources/`, `cutouts/` and their recorded upstream inputs | Local physical cache and protected network templates. |
| `results/nigeria_authoritative_v1/` | Local authoritative solved networks, reproduction results, reports and verification records. |
| `analysis/nigeria_four_horizon/` and earlier run directories | Local preliminary evidence used for reproduction checks. |

The public branch includes the shareable code, inputs and notebook source. The prepared networks, TCN hourly observations, frozen preliminary results and verified model outputs are local research files. Restore them from the corresponding local study records to run the frozen workflow from a new checkout. The [archive inventory](NIGERIA_ARCHIVE_INVENTORY.md) records the completed consolidation and identifies the materials kept in place.

## Run the model

Run one scenario:

```bash
python scripts/run_nigeria_model.py 2030_commercial
```

Run the approved matrix and generate the tables and figures:

```bash
python scripts/run_nigeria_model.py all --cores 12
```

Case IDs are year, scenario and optional emissions budget joined by underscores, such as `2045_blended_cap30`. The default matrix contains 23 cases. It includes the historical benchmark, 12 core projections, two adverse-financing cases, four capped cases and four robustness cases. A solve uses four Gurobi threads. The example schedules up to three solves at once. Use `--cores 4` for serial operation or `--dry-run` to see which rules would run.

Use `python scripts/run_nigeria_model.py report` to build or update the report from the current outputs. Use `python scripts/run_nigeria_model.py 2030_commercial --reproduce` or `python scripts/run_nigeria_model.py reproduce_all --cores 12` to compare verified runs against the frozen preliminary reference set. Reproduction is a check of the frozen reference assumptions. A deliberately modified scenario should use its own run directory and has no requirement to reproduce an earlier result.

## Change an assumption

| Assumption | Where to edit |
|---|---|
| Model year, electricity demand, scenario set | [study.yaml](configs/nigeria_model/study.yaml) under `years` and `matrix`. Enter demand in TWh/year. The 2024 historical case reads the hourly observation table. |
| Nominal WACC and inflation | `reference.nominal_wacc` and `reference.inflation`. Use decimal fractions. `scenarios` can override an individual technology. `gas` intentionally applies the common 14.68% reference rate to CCGT, OCGT and inherited gas steam. Solar and wind can be assigned different rates. |
| CAPEX, lifetime, fixed O&M, VOM and emissions factors | The [reviewed CAPEX anchor](data/nigeria_study/final_v1/costs_revised.csv), selected by `inputs.costs`. Monetary inputs carry explicit units, currency and price year. Use a separate input copy to preserve the reviewed anchor. A scenario can apply a CAPEX multiplier while holding monetary fixed O&M constant. |
| Future technology costs | [technology_cost_components.csv](data/nigeria_four_horizon/technology_cost_components.csv), selected by `inputs.projections`. Each projected year has separate solar, wind, battery power and battery energy ratios. `constant_capex` keeps the anchor for a chosen scenario. |
| Existing gas fleet, availability and efficiency | [reference_fleet.csv](data/nigeria_four_horizon/reference_fleet.csv), selected by `inputs.fleet`. Edit revised technology, installed MW, available MW, net HHV efficiency and the bus for each template. The loader calculates availability from the MW columns. The original and NERC columns document existing evidence. Hydro and renewable stock still come from the selected physical template. |
| New gas, fuel and battery duration | `new_gas_availability`, `new_gas_efficiency`, `fuel` and `battery_hours` in the reference or scenario override. The reference battery duration is six hours. Gas efficiency and cost use an HHV basis. If changing the quote year, also update the price conversion basis and source. |
| Emissions budgets | `emissions_budgets` and the matrix's `budget` key. Specify absolute tonnes as `absolute_tco2` or set a `fraction` of the same-year uncapped `reference` scenario. |

For experiments, copy the study YAML, give it a new `output_root` such as `results/nigeria_authoritative_experiment1`, and pass `--study path/to/study.yaml` to the same commands. This saves the full previous run and prevents earlier outputs from being overwritten by new settings.

## What Snakemake runs

1. [Snakefile.nigeria](Snakefile.nigeria) uses [nigeria_model_config.py](scripts/nigeria_model_config.py) to resolve each case. The effective case settings are tracked as rule parameters, while the physical network, fleet, costs, projections and historical observations are explicit file inputs. A capped case also depends on the fresh uncapped reference metrics for its year. Changing a year or scenario invalidates affected cases. Changing the projection CSV invalidates projected cases.
2. [nigeria_four_horizon.py](scripts/nigeria_four_horizon.py) is the scenario preparation and execution entry point. It updates fleet, availability, weighted demand and costs on the cached network and calls [process_cost_data.py](scripts/process_cost_data.py) for the existing currency conversion and annuity calculation. It writes the effective YAML, prepared network, processed costs and input hashes. Gurobi then optimises that prepared network using the existing [solve_network.py](scripts/solve_network.py) preprocessing, solver settings and constraints.
3. [audit_nigeria_four_horizon.py](scripts/audit_nigeria_four_horizon.py) and [verify_nigeria_2030_inputs.py](scripts/verify_nigeria_2030_inputs.py) check the serialized solve, agreed physics and accounting. The default solver settings apply to every case. A solve that terminates optimally but misses a numerical gate is retained and retried with the tighter options in the YAML. A case is published only after the checks pass.
4. [compare_nigeria_reproduction.py](scripts/compare_nigeria_reproduction.py) compares the resolved settings, static tables, hourly profiles, snapshots, raw and processed costs and the resulting system and asset metrics against the frozen cases in [preliminary_cases.json](configs/nigeria_model/preliminary_cases.json). Input roundoff is limited to 10⁻⁸ absolute. The result comparison retains the established 10⁻⁵ relative tolerance and the 1 MW and 1 MWh capacity tolerances. For physically verified near-optimal solutions, every strict difference stays visible. The summary records whether a small change in emissions or renewable share is within 1 kt or 0.01 percentage points, respectively. The objective and feasibility tolerances remain unchanged.
5. [analyze.py](analysis/nigeria_four_horizon/analyze.py) reads the selected run manifests and produces the tables and figures.

The launcher only selects a Snakemake target and records the command transcript. It keeps its writable Snakemake cache in the workspace. It never copies in a solved preliminary network.

## Find outputs and verify a solve

The current run is under `results/nigeria_authoritative_v1/`. Each `cases/<case>/` directory has `prepared.nc`, `resolved.yaml`, `solved.nc`, `metrics.json`, `manifest.json` and `physical_checks.json`. The manifest contains source and generated fingerprints, the accepted solver termination and the attempt settings. `prepare.log` and `solve.log` show the rule execution. Gurobi logs and attempted networks live in `attempts/default/` and, when used, `attempts/tight/`. The launcher stores exact Snakemake command lines and transcripts in `commands/`.

Check for `manifest.json` with solver status `ok` and termination `optimal`, then read `physical_checks.json`. For a frozen reference run, also check `reproduction.json`. The full reproduction command writes a run-level `verification.json` with each case, accepted attempts, workflow hashes, cap checks and archive fingerprints. Generated reporting is under `report/`, including `results.csv`, historical dispatch figures, financing and capacity plots, mitigation costs and 2045 infrastructure diagnostics. The historical and legacy comparisons also use the local TCN observation CSV, the NERC report extract under `data/nigeria_2030_revision_20261207/sources/`, files under `networks/nigeria_2024_validation/` and `results/nigeria_2024_validation/`, and the pilot tables in `analysis/nigeria_2030_revision_20261207/` with their associated solved networks. The post-organisation dependency inventory records those files.

## Execute the results notebook

Open the notebook from the repository root:

```bash
jupyter lab analysis/Nigeria_WACC_Final_Results.ipynb
```

Select the Python environment with pandas, NumPy and Matplotlib, then choose **Run All**. The notebook reads the authoritative tables, verification summary and case manifests from `results/nigeria_authoritative_v1/`. It checks the files against their recorded fingerprints and uses the verified cases for every figure and table. It can run with Gurobi and Snakemake closed. The executed local copy is `results/nigeria_authoritative_v1/report/Nigeria_WACC_Final_Results.executed.ipynb`. The GitHub copy ships with execution outputs cleared.

## Physical cache provenance and recovery

The expansion template is the existing B2 prepared network under `networks/nigeria_final_v1_B2/`. It comes from the conventional PyPSA-Earth electricity stages through clustering, component addition and preparation. The physical dependencies of that run are pinned in [cache_inputs.json](data/nigeria_study/final_v1/cache_inputs.json). The historical template is the fixed-capacity 2024 prepared network under `networks/nigeria_2024_validation/`, built using [config.nigeria.2024.yaml](configs/config.nigeria.2024.yaml). Neither template contains optimised investment decisions. The authoritative scenario rule prepares a fresh network from the appropriate template each time.

To recreate a missing template from the archived pre-prepare network and cost table, run one of the following with a new tag:

```bash
python scripts/rebuild_nigeria_model_cache.py expansion recovery1
python scripts/rebuild_nigeria_model_cache.py historical recovery1
```

The recovery command uses the original [Snakefile](Snakefile) and its `prepare_network` rule in a separate namespace. Both templates were regenerated from their pre-prepare inputs and matched the originals across the component tables, time series and snapshot weights. Add `--from-physical-cache` if the pre-prepare network is also missing. That mode schedules the electricity, simplification, clustering and component stages from existing base networks, plant assignments, shapes, resource profiles and demand. The dry runs for both that mode and the reference batch use local inputs. Review the rebuilt network against the original fingerprints and component tables before pointing `inputs` at it in a new study YAML. If an upstream cache is missing, restore it from the archived input run. The local record is `results/nigeria_authoritative_v1/cache_recovery_verification.json`.

## Reference decisions and limits

- **2035 demand.** NIRP Table 2 gives 160 TWh of on-grid demand excluding self-generation. Its 2030, 2040 and 2045 figures are 78, 210 and 300 TWh. The revised study retains the corresponding Table 6 model totals of 78, 209 and 301 TWh and uses Table 2 to fill the missing 2035 value. The tables agree on the broad grid-service boundary. They are distinct published series. Annex F's 2035 generation total includes demand-side management and does not supply a replacement demand value. The model retains 160 TWh with that source distinction recorded. [NIRP report](https://ukniaf.ng/wp-content/uploads/2025/02/Nigeria-Integrated-Resource-Plan-report-2025-20-Feb-WEBSITE-FINAL.pdf)
- **Battery projections.** The authoritative input is the separate power and energy file, extracted from the pinned ATB 2025 v2 Moderate R&D-only cases. The extraction script recovers power cost from the intercept and energy cost from the slope across the five published durations. [Extraction script](analysis/nigeria_four_horizon/extract_atb.py) · [ATB storage methodology](https://atb.nlr.gov/electricity/2025/utility-scale_battery_storage)
- **Gas evidence.** The fleet crosswalk uses NERC installed and available MW for matched plants. The unmatched Afam III and MEPP entries retain the legacy 0.217 availability proxy. The 0.46 CCGT and 0.32 OCGT inherited efficiencies are rounded net HHV modelling proxies. Egbin's published net heat rates support the 0.28 gas-steam proxy after adjustment from LHV. Plant-specific 2024 HHV heat rates remain unavailable. The two new gas technologies retain 0.53 and 0.37 efficiency and 0.85 hourly availability. The local evidence register is `analysis/nigeria_four_horizon/REFERENCE_ASSUMPTIONS.md`. [Fleet crosswalk](data/nigeria_four_horizon/reference_fleet.csv)
- **Historical bus and steam discrepancy.** The original clustering retained NG1 0 without a usable connection to the nine-bus main system. The 2024 benchmark retains the historical load assigned there. Forward cases use the nine connected buses. The local historical comparison documents the gap between modelled and reported steam generation. Annual average availability is a deterministic capacity bound. Plant heat rates, gas delivery, the historical merit order and dispatch practices remain uncertain explanations.
- **Interpretation.** The financing cases compare discrete WACC assumptions. The model treats each year independently and uses 2024 weather. Gas-use and transmission results describe model requirements under the specified assumptions. Gas supply deliverability and corridor-level engineering feasibility need separate evidence.

## Local verification records

The original reproduction results and exact run commands are in `results/nigeria_authoritative_v1/verification.json` and `results/nigeria_authoritative_v1/commands/`. The post-organisation checks, dry run and archive fingerprints are under `results/nigeria_authoritative_v1/organisation/`.
