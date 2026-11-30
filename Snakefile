# SPDX-FileCopyrightText:  PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later

import os
import sys
import warnings
import pathlib
import gzip
import shutil

sys.path.append("./scripts")

from pathlib import Path
from shutil import copyfile, move, unpack_archive

from _helpers import (
    BASE_DIR,
    branch,
    check_config_version,
    content_retrieve,
    copy_default_files,
    create_country_list,
    get_datasource_url,
    get_last_commit_message,
    migrate_config,
    update_cutout_config,
)
from build_demand_profiles import get_load_paths_gegis
from retrieve_databundle_light import (
    datafiles_retrivedatabundle,
    get_best_bundles_in_snakemake,
    get_databundle_categories,
)

copy_default_files()


configfile: "config.default.yaml"
configfile: "configs/plotting.default.yaml"
configfile: "configs/solving.default.yaml"
configfile: "configs/bundle_config.yaml"
configfile: "configs/powerplantmatching_config.yaml"
configfile: "config.yaml"


storage:
    provider="http",


check_config_version(config=config)

config = migrate_config(config)

config.update({"git_commit": get_last_commit_message(".")})

# convert country list according to the desired region
config["countries"] = create_country_list(config["countries"])

print(
    "The PyPSA meets Earth initiative also supports dedicated regional models. "
    "See the documentation at "
    "https://pypsa-earth.readthedocs.io/en/latest/user-guide/customization/basic-setup/"
)

# create a list of iteration steps, required to solve the experimental design
# each value is used as wildcard input e.g. solution_{unc}
config["scenario"]["unc"] = [
    f"m{i}" for i in range(config["monte_carlo"]["options"]["samples"])
]

config = update_cutout_config(config)

run = config.get("run", {})
RDIR = run["name"] + "/" if run.get("name") else ""
CDIR = RDIR if not run.get("shared_cutouts") else ""
SECDIR = run["sector_name"] + "/" if run.get("sector_name") else ""
SDIR = config["summary_dir"].strip("/") + f"/{SECDIR}"
RESDIR = config["results_dir"].strip("/") + f"/{SECDIR}"

ATLITE_NPROCESSES = config["atlite"].get("nprocesses", 4)


wildcard_constraints:
    simpl="[a-zA-Z0-9]*|all",
    clusters="[0-9]+(m|flex)?|all|min",
    ll=r"(v|c|l)([0-9\.]+|opt|all)|all",
    opts=r"[-+a-zA-Z0-9\.]*",
    unc=r"[-+a-zA-Z0-9\.]*",
    sopts=r"[-+a-zA-Z0-9\.\s]*",
    discountrate=r"[-+a-zA-Z0-9\.\s]*",
    demand=r"[-+a-zA-Z0-9\.\s]*",
    h2export=r"[0-9]+(\.[0-9]+)?",
    h2import=r"[0-9]+(\.[0-9]+)?",
    planning_horizons="20[2-9][0-9]|2100",
    scope="elec|sec",  # process_cost_data: costs_{year}_{scope}.csv (elec=electricity, sec=sector)
#
# Fix for pre-commit snakefmt linting to induce error
# fmt: off
for include_rule in config.get("custom_rules", []):
    include: include_rule
# fmt: on
rule clean:
    run:
        shell(
            "snakemake -j 1 solve_all_networks --delete-all-output || "
            "snakemake -j 1 solve_all_networks_monte --delete-all-output"
        )
        shell("snakemake -j 1 run_all_scenarios --delete-all-output")


rule solve_all_networks:
    input:
        expand(
            "results/"
            + RDIR
            + "networks/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}.nc",
            **config["scenario"],
        ),


rule plot_all_p_nom:
    input:
        expand(
            "results/"
            + RDIR
            + "plots/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}_p_nom.{ext}",
            **config["scenario"],
            ext=["png", "pdf"],
        ),


rule make_all_summaries:
    input:
        expand(
            "results/"
            + RDIR
            + "summaries/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{country}",
            **config["scenario"],
            country=["all"] + config["countries"],
        ),


rule plot_all_summaries:
    input:
        expand(
            "results/"
            + RDIR
            + "plots/summary_{summary}_elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{country}.{ext}",
            summary=["energy", "costs"],
            **config["scenario"],
            country=["all"] + config["countries"],
            ext=["png", "pdf"],
        ),


if config["enable"].get("retrieve_databundle", True):

    # Collect all databundle categories, except cutouts that are treated separately
    databundle_categories = get_databundle_categories(
        config["databundles"], exclude_categories=["cutouts"]
    )
    # get the best bundles for each category
    bundle_dict = {
        category: get_best_bundles_in_snakemake(config, include_categories=[category])
        for category in databundle_categories
    }

    # List selected bundles for each category
    print("\n====================================================")
    print("Selected bundles for each category:")
    for category, bundles in bundle_dict.items():
        if len(bundles) >= 1:
            print(f"\t{category}: {bundles}")
    print("====================================================\n")

    for category, bundles in bundle_dict.items():
        output_files = datafiles_retrivedatabundle(config, bundles)
        contains_landcover = any([f for f in output_files if "landcover" in f])

        if not bundles:
            continue

        rule:
            name:
                f"retrieve_databundle_{category}"
            params:
                tutorial=config["tutorial"],
                bundles_to_download=bundles,
                hydrobasins_level=config["renewable"]["hydro"]["hydrobasins_level"],
            output:
                expand("{file}", file=output_files),
                branch(contains_landcover, directory("data/landcover")),
            log:
                "logs/" + RDIR + f"retrieve_databundle_{category}.log",
            benchmark:
                "benchmarks/" + RDIR + f"retrieve_databundle_{category}"
            script:
                "scripts/retrieve_databundle_light.py"


if config["enable"].get("download_global_buildings", True):

    rule download_global_buildings:
        params:
            crs=config["crs"],
        output:
            "data/global_buildings/{country}_global_buildings_raw.parquet",
        script:
            "scripts/download_global_buildings.py"


if config["enable"].get("download_osm_data", True):

    rule download_osm_data:
        params:
            countries=config["countries"],
        output:
            cables="resources/" + RDIR + "osm/raw/all_raw_cables.geojson",
            generators="resources/" + RDIR + "osm/raw/all_raw_generators.geojson",
            generators_csv="resources/" + RDIR + "osm/raw/all_raw_generators.csv",
            lines="resources/" + RDIR + "osm/raw/all_raw_lines.geojson",
            substations="resources/" + RDIR + "osm/raw/all_raw_substations.geojson",
        log:
            "logs/" + RDIR + "download_osm_data.log",
        benchmark:
            "benchmarks/" + RDIR + "download_osm_data"
        script:
            "scripts/download_osm_data.py"


rule clean_osm_data:
    params:
        crs=config["crs"],
        clean_osm_data_options=config["osm"]["clean_osm_data"],
    input:
        cables="resources/" + RDIR + "osm/raw/all_raw_cables.geojson",
        generators="resources/" + RDIR + "osm/raw/all_raw_generators.geojson",
        lines="resources/" + RDIR + "osm/raw/all_raw_lines.geojson",
        substations="resources/" + RDIR + "osm/raw/all_raw_substations.geojson",
        country_shapes="resources/" + RDIR + "shapes/country_shapes.geojson",
        offshore_shapes="resources/" + RDIR + "shapes/offshore_shapes.geojson",
        extended_country_shape="resources/"
        + RDIR
        + "shapes/extended_country_shape.geojson",
    output:
        generators="resources/" + RDIR + "osm/clean/all_clean_generators.geojson",
        generators_csv="resources/" + RDIR + "osm/clean/all_clean_generators.csv",
        lines="resources/" + RDIR + "osm/clean/all_clean_lines.geojson",
        substations="resources/" + RDIR + "osm/clean/all_clean_substations.geojson",
    log:
        "logs/" + RDIR + "clean_osm_data.log",
    benchmark:
        "benchmarks/" + RDIR + "clean_osm_data"
    script:
        "scripts/clean_osm_data.py"


rule build_osm_network:
    params:
        build_osm_network=config.get("osm", {}).get("build_osm_network", {}),
        countries=config["countries"],
        crs=config["crs"],
    input:
        generators="resources/" + RDIR + "osm/clean/all_clean_generators.geojson",
        lines="resources/" + RDIR + "osm/clean/all_clean_lines.geojson",
        substations="resources/" + RDIR + "osm/clean/all_clean_substations.geojson",
        country_shapes="resources/" + RDIR + "shapes/country_shapes.geojson",
    output:
        lines="resources/" + RDIR + "base_network/all_lines_build_network.csv",
        converters="resources/" + RDIR + "base_network/all_converters_build_network.csv",
        transformers="resources/"
        + RDIR
        + "base_network/all_transformers_build_network.csv",
        substations="resources/" + RDIR + "base_network/all_buses_build_network.csv",
        lines_geo="resources/" + RDIR + "base_network/all_lines_build_network.geojson",
        converters_geo="resources/"
        + RDIR
        + "base_network/all_converters_build_network.geojson",
        transformers_geo="resources/"
        + RDIR
        + "base_network/all_transformers_build_network.geojson",
        substations_geo="resources/"
        + RDIR
        + "base_network/all_buses_build_network.geojson",
    log:
        "logs/" + RDIR + "build_osm_network.log",
    benchmark:
        "benchmarks/" + RDIR + "build_osm_network"
    script:
        "scripts/build_osm_network.py"


rule build_shapes:
    params:
        build_shape_options=config["build_shape_options"],
        crs=config["crs"],
        countries=config["countries"],
        subregion=config["subregion"],
    input:
        # retrieve_databundle_data may not be defined for default run; relevant only for tutorial to track the gadm shapes contained in the bundle
        databundle=(
            rules.retrieve_databundle_data.output
            if config["tutorial"] and config["enable"]["retrieve_databundle"]
            else []
        ),
        eez="data/eez/eez_v11.gpkg",
    output:
        country_shapes="resources/" + RDIR + "shapes/country_shapes.geojson",
        offshore_shapes="resources/" + RDIR + "shapes/offshore_shapes.geojson",
        extended_country_shape="resources/"
        + RDIR
        + "shapes/extended_country_shape.geojson",
        gadm_shapes="resources/" + RDIR + "shapes/gadm_shapes.geojson",
        subregion_shapes="resources/" + RDIR + "shapes/subregion_shapes.geojson",
        subregion_offshore="resources/" + RDIR + "shapes/subregion_offshore.geojson",
    log:
        "logs/" + RDIR + "build_shapes.log",
    benchmark:
        "benchmarks/" + RDIR + "build_shapes"
    threads: 1
    resources:
        mem_mb=3096,
    script:
        "scripts/build_shapes.py"


def retrieve_subregion(script_name):
    """
    Select whether scripts related to subregions should be retrieved.

    Offshore subregion shapes can be generated from subregion shapes, or provided as a separate custom file.
    """
    subregion_config = config.get("subregion", {"apply_on": []})

    if script_name not in subregion_config["apply_on"]:
        return {}

    method = subregion_config["method"]
    subregion_offshore = "resources/" + RDIR + "shapes/offshore_shapes.geojson"

    if method == "gadm":
        subregion_shapes = "resources/" + RDIR + "shapes/subregion_shapes.geojson"
    elif method == "custom":
        subregion_shapes = subregion_config["path_custom_shapes"]
        if subregion_config["path_custom_offshore"]:
            subregion_offshore = subregion_config["path_custom_offshore"]
    else:
        return {}

    return {
        "subregion_shapes": subregion_shapes,
        "subregion_offshore": subregion_offshore,
        "original_shapes": "resources/" + RDIR + "shapes/country_shapes.geojson",
    }


rule base_network:
    params:
        voltages=config["electricity"]["voltages"],
        transformers=config["transformers"],
        snapshots=config["snapshots"],
        links=config["links"],
        lines=config["lines"],
        hvdc_as_lines=config["electricity"]["hvdc_as_lines"],
        countries=config["countries"],
        base_network=config["base_network"],
    input:
        osm_buses="resources/" + RDIR + "base_network/all_buses_build_network.csv",
        osm_lines="resources/" + RDIR + "base_network/all_lines_build_network.csv",
        osm_converters="resources/"
        + RDIR
        + "base_network/all_converters_build_network.csv",
        osm_transformers="resources/"
        + RDIR
        + "base_network/all_transformers_build_network.csv",
        country_shapes="resources/" + RDIR + "shapes/country_shapes.geojson",
        offshore_shapes="resources/" + RDIR + "shapes/offshore_shapes.geojson",
        custom_line_types="data/custom_line_types.csv",
    output:
        "networks/" + RDIR + "base.nc",
    log:
        "logs/" + RDIR + "base_network.log",
    benchmark:
        "benchmarks/" + RDIR + "base_network"
    threads: 1
    resources:
        mem_mb=500,
    script:
        "scripts/base_network.py"


rule build_bus_regions:
    params:
        alternative_clustering=config["clustering"]["alternative_clustering"],
        crs=config["crs"],
        countries=config["countries"],
    input:
        **retrieve_subregion("cluster_network"),
        country_shapes="resources/" + RDIR + "shapes/country_shapes.geojson",
        offshore_shapes="resources/" + RDIR + "shapes/offshore_shapes.geojson",
        base_network="networks/" + RDIR + "base.nc",
        #gadm_shapes="resources/" + RDIR + "shapes/MAR2.geojson",
        #using this line instead of the following will test updated gadm shapes for MA.
        #To use: downlaod file from the google drive and place it in resources/" + RDIR + "shapes/
        #Link: https://drive.google.com/drive/u/1/folders/1dkW1wKBWvSY4i-XEuQFFBj242p0VdUlM
        gadm_shapes="resources/" + RDIR + "shapes/gadm_shapes.geojson",
    output:
        regions_onshore="resources/" + RDIR + "bus_regions/regions_onshore.geojson",
        regions_offshore="resources/" + RDIR + "bus_regions/regions_offshore.geojson",
    log:
        "logs/" + RDIR + "build_bus_regions.log",
    benchmark:
        "benchmarks/" + RDIR + "build_bus_regions"
    threads: 1
    resources:
        mem_mb=1000,
    script:
        "scripts/build_bus_regions.py"


def terminate_if_cutout_exists(w):
    """
    Check if any of the requested cutout files exist.
    If that's the case, terminate execution to avoid data loss.

    Tutorial cutouts should be removed once they are no longer needed.
    """
    cutout_fl = "cutouts/" + CDIR + f"{w.cutout}.nc"

    if os.path.exists(cutout_fl) and not config["tutorial"]:
        raise Exception(
            f"An option `build_cutout` or `retrieve_cutout` is enabled, while a cutout file '{cutout_fl}' "
            "still exists and risks to be overwritten. If this is an intended behavior, "
            "please move, rename or delete this file and re-run the rule. Otherwise, "
            "just disable the `build_cutout` and `retrieve_cutout` rule in the config file."
        )

    return []


if config["enable"].get("build_cutout", False):

    rule build_cutout:
        params:
            snapshots=config["snapshots"],
            cutouts=config["atlite"]["cutouts"],
        input:
            check=terminate_if_cutout_exists,
            onshore_shapes="resources/" + RDIR + "shapes/country_shapes.geojson",
            offshore_shapes="resources/" + RDIR + "shapes/offshore_shapes.geojson",
        output:
            "cutouts/" + CDIR + "{cutout}.nc",
        log:
            "logs/" + RDIR + "build_cutout/{cutout}.log",
        benchmark:
            "benchmarks/" + RDIR + "build_cutout_{cutout}"
        threads: ATLITE_NPROCESSES
        resources:
            mem_mb=ATLITE_NPROCESSES * 1000,
        script:
            "scripts/build_cutout.py"


if config["enable"].get("retrieve_cutout", False):

    cutout_to_download = get_best_bundles_in_snakemake(
        config, include_categories=["cutouts"]
    )

    print("Cutout to download: ", cutout_to_download)

    rule retrieve_cutout:
        params:
            tutorial=config["tutorial"],
            bundles_to_download=cutout_to_download,
            hydrobasins_level=[],
        input:
            check=terminate_if_cutout_exists,
            onshore_shapes="resources/" + RDIR + "shapes/country_shapes.geojson",
            offshore_shapes="resources/" + RDIR + "shapes/offshore_shapes.geojson",
        output:
            "cutouts/" + CDIR + "{cutout}.nc",
        log:
            "logs/" + RDIR + "retrieve_cutout/{cutout}.log",
        benchmark:
            "benchmarks/" + RDIR + "retrieve_cutout_{cutout}"
        script:
            "scripts/retrieve_databundle_light.py"


if config["enable"].get("build_natura_raster", False):

    rule build_natura_raster:
        params:
            area_crs=config["crs"]["area_crs"],
            natura=config["natura"],
            disable_progress=not config["enable"]["progress_bar"],
        input:
            shapefiles_land="data/landcover",
            cutouts=expand(
                "cutouts/" + CDIR + "{cutout}.nc",
                cutout=[c["cutout"] for _, c in config["renewable"].items()],
            ),
            country_shapes="resources/" + RDIR + "shapes/country_shapes.geojson",
            offshore_shapes="resources/" + RDIR + "shapes/offshore_shapes.geojson",
        output:
            "resources/" + RDIR + "natura.tiff",
        log:
            "logs/" + RDIR + "build_natura_raster.log",
        benchmark:
            "benchmarks/" + RDIR + "build_natura_raster"
        script:
            "scripts/build_natura_raster.py"


if not config["enable"].get("build_natura_raster", False):

    rule copy_defaultnatura_tiff:
        input:
            "data/natura/natura.tiff",
        output:
            "resources/" + RDIR + "natura.tiff",
        run:
            import shutil

            shutil.copyfile(input[0], output[0])


country_data = config["costs"].get("country_specific_data", "")
countries = config.get("countries", [])

if country_data and countries == [country_data]:
    cost_directory = f"{country_data}/"
elif country_data:
    cost_directory = f"{country_data}/"
    warnings.warn(
        f"'country_specific_data' is set to '{country_data}', but 'countries' is {countries}. Make sure the '{country_data}' directory exists and that this is intentional."
    )
else:
    cost_directory = ""


if config["enable"].get("retrieve_cost_data", True):

    rule retrieve_cost_data:
        params:
            version=config["costs"]["technology_data_version"],
        input:
            storage.http(
                f"https://raw.githubusercontent.com/PyPSA/technology-data/{config['costs']['technology_data_version']}/outputs/{cost_directory}"
                + "costs_{planning_horizons}.csv",
                keep_local=True,
            ),
        output:
            "resources/" + RDIR + "costs_{planning_horizons}.csv",
        log:
            "logs/" + RDIR + "retrieve_cost_data_{planning_horizons}.log",
        resources:
            mem_mb=5000,
        run:
            move(input[0], output[0])


rule process_cost_data:
    wildcard_constraints:
        scope=r"elec|sec",
    params:
        costs=config["costs"],
        max_hours=config["electricity"]["max_hours"],
        storage_techs=config["storage_techs"],
    input:
        network="networks/" + RDIR + "base.nc",
        costs=branch(
            config["enable"].get("retrieve_cost_data", True),
            "resources/" + RDIR + "costs_{planning_horizons}.csv",
            "data/costs.csv",
        ),
    output:
        "resources/" + RDIR + "costs_{planning_horizons}_{scope}.csv",
    log:
        "logs/" + RDIR + "build_cost_data_{planning_horizons}_{scope}.log",
    benchmark:
        "benchmarks/" + RDIR + "build_cost_data_{planning_horizons}_{scope}"
    threads: 1
    resources:
        mem_mb=4000,
    script:
        "scripts/process_cost_data.py"


rule build_demand_profiles:
    params:
        snapshots=config["snapshots"],
        load_options=config["load_options"],
        countries=config["countries"],
    input:
        base_network="networks/" + RDIR + "base.nc",
        regions="resources/" + RDIR + "bus_regions/regions_onshore.geojson",
        load=branch(
            config["load_options"].get("source", "gegis") in ["gegis", "ssp"],
            get_load_paths_gegis("data", config),
            "data/demand/forecasts_on_historical_period.parquet",
        ),
        #gadm_shapes="resources/" + RDIR + "shapes/MAR2.geojson",
        #using this line instead of the following will test updated gadm shapes for MA.
        #To use: downlaod file from the google drive and place it in resources/" + RDIR + "shapes/
        #Link: https://drive.google.com/drive/u/1/folders/1dkW1wKBWvSY4i-XEuQFFBj242p0VdUlM
        gadm_shapes="resources/" + RDIR + "shapes/gadm_shapes.geojson",
    output:
        "resources/" + RDIR + "demand_profiles.csv",
    log:
        "logs/" + RDIR + "build_demand_profiles.log",
    benchmark:
        "benchmarks/" + RDIR + "build_demand_profiles"
    threads: 1
    resources:
        mem_mb=3000,
    script:
        "scripts/build_demand_profiles.py"


def inputs_hydro(w):
    if w.technology == "hydro":
        HYDRO_PROFILES = {
            "hydro_capacities": config["renewable"]["hydro"]["hydro_capacities"],
            "eia_hydro_generation": "data/eia_hydro_annual_generation.csv",
            "irena_stats": "data/IRENA_Statistics_Extract_2025H2.xlsx",
            "powerplants": "resources/" + RDIR + "powerplants.csv",
            "hydrobasins": config["renewable"]["hydro"]["resource"]["hydrobasins"],
        }
        return HYDRO_PROFILES
    else:
        return {}


rule build_renewable_profiles:
    params:
        crs=config["crs"],
        renewable=config["renewable"],
        countries=config["countries"],
        alternative_clustering=config["clustering"]["alternative_clustering"],
    input:
        unpack(inputs_hydro),
        natura="resources/" + RDIR + "natura.tiff",
        copernicus="data/copernicus/PROBAV_LC100_global_v3.0.1_2019-nrt_Discrete-Classification-map_EPSG-4326.tif",
        gebco="data/gebco/GEBCO_2025_sub_ice.nc",
        country_shapes="resources/" + RDIR + "shapes/country_shapes.geojson",
        offshore_shapes="resources/" + RDIR + "shapes/offshore_shapes.geojson",
        regions=lambda w: (
            "resources/" + RDIR + "bus_regions/regions_onshore.geojson"
            if w.technology in ("onwind", "solar", "hydro", "csp")
            else "resources/" + RDIR + "bus_regions/regions_offshore.geojson"
        ),
        cutout=lambda w: "cutouts/"
        + CDIR
        + config["renewable"][w.technology]["cutout"]
        + ".nc",
    output:
        profile="resources/" + RDIR + "renewable_profiles/profile_{technology}.nc",
    log:
        "logs/" + RDIR + "build_renewable_profile_{technology}.log",
    benchmark:
        "benchmarks/" + RDIR + "build_renewable_profiles_{technology}"
    threads: ATLITE_NPROCESSES
    resources:
        mem_mb=ATLITE_NPROCESSES * 5000,
    script:
        "scripts/build_renewable_profiles.py"


rule build_powerplants:
    params:
        geo_crs=config["crs"]["geo_crs"],
        countries=config["countries"],
        gadm_layer_id=config["build_shape_options"]["gadm_layer_id"],
        alternative_clustering=config["clustering"]["alternative_clustering"],
        powerplants_filter=config["electricity"]["powerplants_filter"],
        custom_powerplants=config["electricity"]["custom_powerplants"],
    input:
        base_network="networks/" + RDIR + "base.nc",
        pm_config="configs/powerplantmatching_config.yaml",
        custom_powerplants=branch(
            config["electricity"]["custom_powerplants"]["method"] is not False,
            config["electricity"]["custom_powerplants"]["filepaths"],
            [],
        ),
        osm_powerplants="resources/" + RDIR + "osm/clean/all_clean_generators.csv",
        #gadm_shapes="resources/" + RDIR + "shapes/MAR2.geojson",
        #using this line instead of the following will test updated gadm shapes for MA.
        #To use: downlaod file from the google drive and place it in resources/" + RDIR + "shapes/
        #Link: https://drive.google.com/drive/u/1/folders/1dkW1wKBWvSY4i-XEuQFFBj242p0VdUlM
        gadm_shapes="resources/" + RDIR + "shapes/gadm_shapes.geojson",
    output:
        powerplants="resources/" + RDIR + "powerplants.csv",
        powerplants_osm2pm="resources/" + RDIR + "powerplants_osm2pm.csv",
    log:
        "logs/" + RDIR + "build_powerplants.log",
    benchmark:
        "benchmarks/" + RDIR + "build_powerplants"
    threads: 1
    resources:
        mem_mb=500,
    script:
        "scripts/build_powerplants.py"


rule add_electricity:
    params:
        countries=config["countries"],
        output_currency=config["costs"]["output_currency"],
        fill_values=config["costs"]["fill_values"],
        conventional=config.get("conventional", {}),
        electricity=config["electricity"],
        alternative_clustering=config["clustering"]["alternative_clustering"],
        renewable=config["renewable"],
        length_factor=config["lines"]["length_factor"],
        existing_capacities=config["existing_capacities"],
        battery_techs=config["storage_techs"]["battery"],
    input:
        **{
            f"profile_{tech}": "resources/"
            + RDIR
            + f"renewable_profiles/profile_{tech}.nc"
            for tech in config["renewable"]
            if tech in config["electricity"]["renewable_carriers"]
        },
        **{
            f"conventional_{carrier}_{attr}": fn
            for carrier, d in config.get("conventional", {None: {}}).items()
            for attr, fn in d.items()
            if str(fn).startswith("data/")
        },
        base_network="networks/" + RDIR + "base.nc",
        tech_costs="resources/"
        + RDIR
        + f"costs_{config['scenario']['planning_horizons'][0]}_elec.csv",
        powerplants="resources/" + RDIR + "powerplants.csv",
        #gadm_shapes="resources/" + RDIR + "shapes/MAR2.geojson",
        #using this line instead of the following will test updated gadm shapes for MA.
        #To use: downlaod file from the google drive and place it in resources/" + RDIR + "shapes/
        #Link: https://drive.google.com/drive/u/1/folders/1dkW1wKBWvSY4i-XEuQFFBj242p0VdUlM
        gadm_shapes="resources/" + RDIR + "shapes/gadm_shapes.geojson",
        hydro_capacities=config["renewable"]["hydro"]["hydro_capacities"],
        demand_profiles="resources/" + RDIR + "demand_profiles.csv",
        nuclear_p_max_pu="data/nuclear_p_max_pu.csv",
    output:
        "networks/" + RDIR + "elec.nc",
    log:
        "logs/" + RDIR + "add_electricity.log",
    benchmark:
        "benchmarks/" + RDIR + "add_electricity"
    threads: 1
    resources:
        mem_mb=3000,
    script:
        "scripts/add_electricity.py"


rule simplify_network:
    params:
        aggregation_strategies=config["clustering"]["aggregation_strategies"],
        renewable=config["renewable"],
        crs=config["crs"],
        clustering=config["clustering"],
        countries=config["countries"],
        build_shape_options=config["build_shape_options"],
        electricity=config["electricity"],
        config_lines=config["lines"],
        config_links=config["links"],
        focus_weights=config.get("focus_weights", None),
    input:
        **retrieve_subregion("simplify_network"),
        network="networks/" + RDIR + "elec.nc",
        regions_onshore="resources/" + RDIR + "bus_regions/regions_onshore.geojson",
        regions_offshore="resources/" + RDIR + "bus_regions/regions_offshore.geojson",
    output:
        network="networks/" + RDIR + "elec_s{simpl}.nc",
        regions_onshore="resources/"
        + RDIR
        + "bus_regions/regions_onshore_elec_s{simpl}.geojson",
        regions_offshore="resources/"
        + RDIR
        + "bus_regions/regions_offshore_elec_s{simpl}.geojson",
        busmap="resources/" + RDIR + "bus_regions/busmap_elec_s{simpl}.csv",
    log:
        "logs/" + RDIR + "simplify_network/elec_s{simpl}.log",
    benchmark:
        "benchmarks/" + RDIR + "simplify_network/elec_s{simpl}"
    threads: 1
    resources:
        mem_mb=4000,
    script:
        "scripts/simplify_network.py"


rule cluster_network:
    params:
        aggregation_strategies=config["clustering"]["aggregation_strategies"],
        build_shape_options=config["build_shape_options"],
        electricity=config["electricity"],
        length_factor=config["lines"]["length_factor"],
        renewable=config["renewable"],
        crs=config["crs"],
        countries=config["countries"],
        clustering=config["clustering"],
        focus_weights=config.get("focus_weights", None),
        custom_busmap=config["enable"].get("custom_busmap", False),
    input:
        **retrieve_subregion("cluster_network"),
        network="networks/" + RDIR + "elec_s{simpl}.nc",
        country_shapes="resources/" + RDIR + "shapes/country_shapes.geojson",
        regions_onshore="resources/"
        + RDIR
        + "bus_regions/regions_onshore_elec_s{simpl}.geojson",
        regions_offshore="resources/"
        + RDIR
        + "bus_regions/regions_offshore_elec_s{simpl}.geojson",
        #gadm_shapes="resources/" + RDIR + "shapes/MAR2.geojson",
        #using this line instead of the following will test updated gadm shapes for MA.
        #To use: downlaod file from the google drive and place it in resources/" + RDIR + "shapes/
        #Link: https://drive.google.com/drive/u/1/folders/1dkW1wKBWvSY4i-XEuQFFBj242p0VdUlM
        gadm_shapes="resources/" + RDIR + "shapes/gadm_shapes.geojson",
        # busmap=ancient('resources/" + RDIR + "bus_regions/busmap_elec_s{simpl}.csv'),
        custom_busmap=(
            "data/custom_busmap_elec_s{simpl}_{clusters}.csv"
            if config["enable"].get("custom_busmap", False)
            else []
        ),
        tech_costs="resources/"
        + RDIR
        + f"costs_{config['scenario']['planning_horizons'][0]}_elec.csv",
    output:
        network=branch(
            config["augmented_line_connection"].get("add_to_snakefile", False) == True,
            "networks/" + RDIR + "elec_s{simpl}_{clusters}_pre_augmentation.nc",
            "networks/" + RDIR + "elec_s{simpl}_{clusters}.nc",
        ),
        regions_onshore="resources/"
        + RDIR
        + "bus_regions/regions_onshore_elec_s{simpl}_{clusters}.geojson",
        regions_offshore="resources/"
        + RDIR
        + "bus_regions/regions_offshore_elec_s{simpl}_{clusters}.geojson",
        busmap="resources/" + RDIR + "bus_regions/busmap_elec_s{simpl}_{clusters}.csv",
        linemap="resources/" + RDIR + "bus_regions/linemap_elec_s{simpl}_{clusters}.csv",
    log:
        "logs/" + RDIR + "cluster_network/elec_s{simpl}_{clusters}.log",
    benchmark:
        "benchmarks/" + RDIR + "cluster_network/elec_s{simpl}_{clusters}"
    threads: 1
    resources:
        mem_mb=3000,
    script:
        "scripts/cluster_network.py"


solar_rooftop_config = config["sector"]["solar_rooftop"]
if isinstance(solar_rooftop_config, dict):
    solar_rooftop_enable = (
        solar_rooftop_config["enable"] and solar_rooftop_config["use_building_size"]
    )
    solar_rooftop_params = {
        "solar_rooftop_enable": solar_rooftop_enable,
        "install_ratio": solar_rooftop_config["install_ratio"],
        "tolerance": solar_rooftop_config["tolerance"],
    }
else:
    solar_rooftop_params = {}
    solar_rooftop_enable = config["sector"]["solar_rooftop"]


rule cluster_global_buildings:
    params:
        **solar_rooftop_params,
        crs=config["crs"],
    input:
        country_buildings="data/global_buildings/{country}_global_buildings_raw.parquet",
        regions_onshore="resources/"
        + RDIR
        + "bus_regions/regions_onshore_elec_s{simpl}_{clusters}.geojson",
    output:
        solar_rooftop_layout=branch(
            solar_rooftop_enable,
            "resources/"
            + RDIR
            + "solar_rooftop/solar_rooftop_layout_elec_s{simpl}_{clusters}_{country}.csv",
        ),
    script:
        "scripts/cluster_global_buildings.py"


if config["augmented_line_connection"].get("add_to_snakefile") == True:

    rule augmented_line_connections:
        params:
            lines=config["lines"],
            augmented_line_connection=config["augmented_line_connection"],
            hvdc_as_lines=config["electricity"]["hvdc_as_lines"],
            electricity=config["electricity"],
        input:
            tech_costs="resources/"
            + RDIR
            + f"costs_{config['scenario']['planning_horizons'][0]}_elec.csv",
            network="networks/" + RDIR + "elec_s{simpl}_{clusters}_pre_augmentation.nc",
            regions_onshore="resources/"
            + RDIR
            + "bus_regions/regions_onshore_elec_s{simpl}_{clusters}.geojson",
            regions_offshore="resources/"
            + RDIR
            + "bus_regions/regions_offshore_elec_s{simpl}_{clusters}.geojson",
        output:
            network="networks/" + RDIR + "elec_s{simpl}_{clusters}.nc",
        log:
            "logs/" + RDIR + "augmented_line_connections/elec_s{simpl}_{clusters}.log",
        benchmark:
            "benchmarks/" + RDIR + "augmented_line_connections/elec_s{simpl}_{clusters}"
        threads: 1
        resources:
            mem_mb=3000,
        script:
            "scripts/augmented_line_connections.py"


rule add_extra_components:
    params:
        storage_techs=config["storage_techs"],
        transmission_efficiency=config["sector"]["transmission_efficiency"],
        electricity=config["electricity"],
        csp_model=config["renewable"]["csp"]["csp_model"],
    input:
        network="networks/" + RDIR + "elec_s{simpl}_{clusters}.nc",
        tech_costs="resources/"
        + RDIR
        + f"costs_{config['scenario']['planning_horizons'][0]}_elec.csv",
    output:
        "networks/" + RDIR + "elec_s{simpl}_{clusters}_ec.nc",
    log:
        "logs/" + RDIR + "add_extra_components/elec_s{simpl}_{clusters}.log",
    benchmark:
        "benchmarks/" + RDIR + "add_extra_components/elec_s{simpl}_{clusters}_ec"
    threads: 1
    resources:
        mem_mb=3000,
    script:
        "scripts/add_extra_components.py"


rule assign_costs:
    params:
        electricity=config["electricity"],
        length_factor=config["lines"]["length_factor"],
        hydro_capital_cost=config["renewable"]["hydro"].get("hydro_capital_cost", False),
        output_currency=config["costs"]["output_currency"],
        storage_techs=config["storage_techs"],
    input:
        network="networks/" + RDIR + "elec_s{simpl}_{clusters}_ec.nc",
        tech_costs="resources/" + RDIR + "costs_{planning_horizons}_elec.csv",  # {scope} from process_cost_data
    output:
        network="networks/"
        + RDIR
        + "elec_s{simpl}_{clusters}_ec_{planning_horizons}.nc",
        connection_costs="resources/"
        + RDIR
        + "bus_regions/connection_costs_s{simpl}_{clusters}_{planning_horizons}.csv",
    log:
        "logs/" + RDIR + "assign_costs/elec_s{simpl}_{clusters}_{planning_horizons}.log",
    benchmark:
        (
            "benchmarks/"
            + RDIR
            + "assign_costs/elec_s{simpl}_{clusters}_{planning_horizons}"
        )
    threads: 1
    resources:
        mem_mb=2000,
    script:
        "scripts/assign_costs.py"


if config["co2"]["automatic_emission"]["enable"]:

    rule retrieve_emissions:
        input:
            storage.http(
                "https://jeodpp.jrc.ec.europa.eu/ftp/jrc-opendata/EDGAR/datasets/v60_GHG/CO2_excl_short-cycle_org_C/v60_GHG_CO2_excl_short-cycle_org_C_1970_2018.zip",
                keep_local=True,
            ),
        output:
            edgar_folder=directory("data/co2_emissions/"),
            edgar_zip="data/co2_emissions/v60_GHG_CO2_excl_short-cycle_org_C_1970_2018.zip",
            edgar_xlsx="data/co2_emissions/v60_CO2_excl_short-cycle_org_C_1970_2018.xls",
        log:
            "logs/" + RDIR + "retrieve_emissions.log",
        run:
            move(input[0], output.edgar_zip)
            unpack_archive(output.edgar_zip, extract_dir=output.edgar_folder)

    rule build_co2_emissions:
        input:
            edgar="data/co2_emissions/v60_CO2_excl_short-cycle_org_C_1970_2018.xls",
        output:
            emissions="resources/" + RDIR + "co2_emissions_elec_and_heat.csv",
        log:
            "logs/" + RDIR + "build_co2_emissions.log",
        benchmark:
            "benchmarks/" + RDIR + "build_co2_emissions"
        resources:
            mem_mb=2000,
        script:
            "scripts/build_co2_emissions.py"


rule prepare_network:
    params:
        links=config["links"],
        lines=config["lines"],
        s_max_pu=config["lines"]["s_max_pu"],
        electricity=config["electricity"],
        co2=config["co2"],
    input:
        "networks/" + RDIR + "elec_s{simpl}_{clusters}_ec_{planning_horizons}.nc",
        **branch(
            config["co2"]["automatic_emission"]["enable"],
            {"emissions": "resources/" + RDIR + "co2_emissions_elec_and_heat.csv"},
        ),
        tech_costs="resources/" + RDIR + "costs_{planning_horizons}_elec.csv",
    output:
        "networks/"
        + RDIR
        + "elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}.nc",
    log:
        "logs/"
        + RDIR
        + "prepare_network/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}.log",
    benchmark:
        (
            "benchmarks/"
            + RDIR
            + "prepare_network/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}"
        )
    threads: 1
    resources:
        mem_mb=4000,
    script:
        "scripts/prepare_network.py"


def memory(w):
    factor = 3.0
    for o in w.opts.split("-"):
        m = re.match(r"^(\d+)h$", o, re.IGNORECASE)
        if m is not None:
            factor /= int(m.group(1))
            break
    for o in w.opts.split("-"):
        m = re.match(r"^(\d+)seg$", o, re.IGNORECASE)
        if m is not None:
            factor *= int(m.group(1)) / 8760
            break
    if w.clusters.endswith("m"):
        return int(factor * (18000 + 180 * int(w.clusters[:-1])))
    elif w.clusters.endswith("flex"):
        return int(factor * (18000 + 180 * int(w.clusters[:-4])))
    elif w.clusters == "all":
        return int(factor * (18000 + 180 * 4000))
    elif w.clusters == "min":
        return int(factor * (18000 + 180 * 20))
    else:
        return int(factor * (10000 + 195 * int(w.clusters)))


if config["monte_carlo"]["options"].get("add_to_snakefile", False) == False:

    rule solve_network:
        params:
            solving=config["solving"],
            augmented_line_connection=config["augmented_line_connection"],
            policy_config=config["policy_config"],
        input:
            network="networks/"
            + RDIR
            + "elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}.nc",
            agg_p_nom_minmax=config["electricity"]["agg_p_nom_limits"]["file"],  # ensure the CSV with capacity constraints is copied into the shadow directory (needed on Windows, since shadowed scripts can’t access files outside `input`)
        output:
            "results/"
            + RDIR
            + "networks/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}.nc",
        log:
            solver=os.path.normpath(
                "logs/"
                + RDIR
                + "solve_network/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}_solver.log"
            ),
            python="logs/"
            + RDIR
            + "solve_network/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}_python.log",
        benchmark:
            (
                "benchmarks/"
                + RDIR
                + "solve_network/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}"
            )
        threads: 20
        resources:
            mem=memory,
        shadow:
            "copy-minimal" if os.name == "nt" else "shallow"
        script:
            "scripts/solve_network.py"


if config["monte_carlo"]["options"].get("add_to_snakefile", False) == True:

    rule monte_carlo:
        params:
            monte_carlo=config["monte_carlo"],
        input:
            "networks/"
            + RDIR
            + "elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}.nc",
        output:
            "networks/"
            + RDIR
            + "elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}_{unc}.nc",
        log:
            "logs/"
            + RDIR
            + "prepare_network/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}_{unc}.log",
        benchmark:
            (
                "benchmarks/"
                + RDIR
                + "prepare_network/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}_{unc}"
            )
        threads: 1
        resources:
            mem_mb=4000,
        script:
            "scripts/monte_carlo.py"

    rule solve_monte:
        input:
            expand(
                "networks/"
                + RDIR
                + "elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}_{unc}.nc",
                **config["scenario"],
            ),

    rule solve_network:
        params:
            solving=config["solving"],
            augmented_line_connection=config["augmented_line_connection"],
            policy_config=config["policy_config"],
        input:
            network="networks/"
            + RDIR
            + "elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}_{unc}.nc",
            agg_p_nom_minmax=config["electricity"]["agg_p_nom_limits"]["file"],  # ensure the CSV with capacity constraints is copied into the shadow directory (needed on Windows, since shadowed scripts can’t access files outside `input`)
        output:
            "results/"
            + RDIR
            + "networks/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}_{unc}.nc",
        log:
            solver=os.path.normpath(
                "logs/"
                + RDIR
                + "solve_network/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}_{unc}_solver.log"
            ),
            python="logs/"
            + RDIR
            + "solve_network/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}_{unc}_python.log",
            memory="logs/"
            + RDIR
            + "solve_network/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}_{unc}_memory.log",
        benchmark:
            (
                "benchmarks/"
                + RDIR
                + "solve_network/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}_{unc}"
            )
        threads: 20
        resources:
            mem_mb=memory,
        shadow:
            "copy-minimal" if os.name == "nt" else "shallow"
        script:
            "scripts/solve_network.py"

    rule solve_all_networks_monte:
        input:
            expand(
                "results/"
                + RDIR
                + "networks/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}_{unc}.nc",
                **config["scenario"],
            ),


def input_make_summary(w):
    if w.ll.endswith("all"):
        ll = config["scenario"]["ll"]
        if len(w.ll) == 4:
            ll = [l for l in ll if l[0] == w.ll[0]]
    else:
        ll = w.ll
    return expand(
        "results/"
        + RDIR
        + "networks/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}.nc",
        ll=ll,
        planning_horizons=config["scenario"]["planning_horizons"],
        **{
            k: config["scenario"][k] if getattr(w, k) == "all" else getattr(w, k)
            for k in ["simpl", "clusters", "opts"]
        },
    )


rule make_summary:
    params:
        ll=config["scenario"]["ll"],
        scenario=config["scenario"],
    input:
        input_make_summary,
        tech_costs=expand(
            "resources/" + RDIR + "costs_{planning_horizons}_elec.csv",
            planning_horizons=config["scenario"]["planning_horizons"],
        ),
    output:
        directory(
            "results/"
            + RDIR
            + "summaries/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{country}"
        ),
    log:
        "logs/"
        + RDIR
        + "make_summary/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{country}.log",
    script:
        "scripts/make_summary.py"


rule prepare_sector_networks:
    input:
        expand(
            RESDIR
            + "prenetworks/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}.nc",
            **config["scenario"],
            **config["costs"],
        ),


rule solve_sector_networks:
    input:
        expand(
            RESDIR
            + "postnetworks/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}_{demand}_{h2export}export_{h2import}import.nc",
            **config["scenario"],
            **config["costs"],
            **config["export"],
            h2import=config["import"]["limit"],
        ),


rule prepare_ports:
    input:
        ports="data/ports/UpdatedPub150.csv",
    params:
        custom_export=config["custom_data"]["export_ports"],
    output:
        ports="resources/" + SECDIR + "ports.csv",
        export_ports="resources/" + SECDIR + "export_ports.csv",
    script:
        "scripts/prepare_ports.py"


rule prepare_airports:
    params:
        airport_sizing_factor=config["sector"]["airport_sizing_factor"],
        airport_custom_data=config["custom_data"]["airports"],
    input:
        airports_raw="data/airports_raw.csv",
        runways_raw="data/runways_raw.csv",
    output:
        ports="resources/" + SECDIR + "airports.csv",
    script:
        "scripts/prepare_airports.py"


rule prepare_urban_percent:
    input:
        urban_percent_raw="data/urban_percent_raw.csv",
    output:
        urban_percent="resources/" + SECDIR + "urban_percent.csv",
    script:
        "scripts/prepare_urban_percent.py"


rule prepare_transport_data_input:
    input:
        n_vehicles_raw="data/n_vehicles_raw.csv",
        transport_emissions_raw="data/transport_emissions_raw.csv",
    output:
        transport_data_input="resources/" + SECDIR + "transport_data.csv",
    script:
        "scripts/prepare_transport_data_input.py"


rule retrieve_potash_data:
    input:
        potash_zip=storage.http(
            "https://pubs.usgs.gov/sir/2010/5090/s/PotashGIS.zip",
            keep_local=True,
        ),
    output:
        potash_dir=directory("data/potash_gis"),
        potash_files="data/potash_gis/PotashGIS/global_potash/Shapefiles/PotashTracts.shp",
    run:
        unpack_archive(str(input.potash_zip), output["potash_dir"])


if (
    not config["custom_data"]["h2_underground"]
    and config["sector"]["hydrogen"]["underground_storage"]["enabled"]
):

    rule build_salt_cavern_potentials:
        input:
            copernicus="data/copernicus/PROBAV_LC100_global_v3.0.1_2019-nrt_Discrete-Classification-map_EPSG-4326.tif",
            regions_onshore="resources/"
            + RDIR
            + "bus_regions/regions_onshore_elec_s{simpl}_{clusters}.geojson",
            regions_offshore="resources/"
            + RDIR
            + "bus_regions/regions_offshore_elec_s{simpl}_{clusters}.geojson",
            potash_shp="data/potash_gis/PotashGIS/global_potash/Shapefiles/PotashTracts.shp",
        output:
            h2_cavern="resources/"
            + RDIR
            + "salt_cavern_potentials_s{simpl}_{clusters}.csv",
        params:
            crs=config["crs"],
            underground_storage=config["sector"]["hydrogen"]["underground_storage"],
        threads: 1
        resources:
            mem_mb=2000,
        script:
            "scripts/build_salt_cavern_potentials.py"


if not config["custom_data"]["gas_network"]:

    rule retrieve_gas_network:
        params:
            url_ggit=get_datasource_url("pipelines_gem"),
            url_iggielgn=get_datasource_url("gas_network_iggielgn"),
        output:
            ggit_raw="data/gas_network/ggit_pipelines_raw.csv",
            iggielgn_dir=directory("data/gas_network/scigrid-gas"),
        script:
            "scripts/retrieve_gas_network.py"

    rule prepare_gas_network:
        params:
            gas_config=config["sector"]["gas"],
            alternative_clustering=config["clustering"]["alternative_clustering"],
            custom_gas_network=config["custom_data"]["gas_network"],
            hydrogen_config=config["sector"]["hydrogen"],
        input:
            regions_onshore="resources/"
            + RDIR
            + "bus_regions/regions_onshore_elec_s{simpl}_{clusters}.geojson",
            ggit_raw="data/gas_network/ggit_pipelines_raw.csv",
            iggielgn_dir="data/gas_network/scigrid-gas",
        output:
            clustered_gas_network="resources/"
            + SECDIR
            + "gas_networks/gas_network_elec_s{simpl}_{clusters}.csv",
            h2_pipeline_import_nodes="resources/"
            + SECDIR
            + "gas_networks/h2_pipeline_import_nodes_elec_s{simpl}_{clusters}.csv",
            # TODO: Should be a own snakemake rule
            # gas_network_fig_1="resources/gas_networks/existing_gas_pipelines_{simpl}_{clusters}.png",
            # gas_network_fig_2="resources/gas_networks/clustered_gas_pipelines_{simpl}_{clusters}.png",
        script:
            "scripts/prepare_gas_network.py"


sector_enable = config["sector"]["enable"]

TRANSPORT = {
    "transport": "resources/"
    + SECDIR
    + "demand/transport_s{simpl}_{clusters}_{planning_horizons}.csv",
    "avail_profile": "resources/"
    + SECDIR
    + "pattern_profiles/avail_profile_s{simpl}_{clusters}_{planning_horizons}.csv",
    "dsm_profile": "resources/"
    + SECDIR
    + "pattern_profiles/dsm_profile_s{simpl}_{clusters}_{planning_horizons}.csv",
    "nodal_transport_data": "resources/"
    + SECDIR
    + "demand/nodal_transport_data_s{simpl}_{clusters}_{planning_horizons}.csv",
}

HEAT = {
    "heat_demand": "resources/"
    + SECDIR
    + "demand/heat/heat_demand_s{simpl}_{clusters}_{planning_horizons}.csv",
    "ashp_cop": "resources/"
    + SECDIR
    + "demand/heat/ashp_cop_s{simpl}_{clusters}_{planning_horizons}.csv",
    "gshp_cop": "resources/"
    + SECDIR
    + "demand/heat/gshp_cop_s{simpl}_{clusters}_{planning_horizons}.csv",
    "solar_thermal": "resources/"
    + SECDIR
    + "demand/heat/solar_thermal_s{simpl}_{clusters}_{planning_horizons}.csv",
    "district_heat_share": "resources/"
    + SECDIR
    + "demand/heat/district_heat_share_s{simpl}_{clusters}_{planning_horizons}.csv",
}


rule prepare_sector_network:
    params:
        electricity=config["electricity"],
        h2_underground=config["custom_data"]["h2_underground"],
        countries=config["countries"],
        gadm_layer_id=config["build_shape_options"]["gadm_layer_id"],
        alternative_clustering=config["clustering"]["alternative_clustering"],
        h2_policy=config["policy_config"]["hydrogen"],
        sector_options=config["sector"],
        foresight=config["foresight"],
        water_costs=config["custom_data"]["water_costs"],
        co2=config["co2"],
        demand_scenario=config["demand_data"]["scenario"],
    input:
        **branch(sector_enable["land_transport"], TRANSPORT),
        **branch(sector_enable["heat"], HEAT),
        **branch(
            config["custom_data"]["h2_underground"]
            or config["sector"]["hydrogen"]["underground_storage"]["enabled"],
            {
                "h2_cavern": branch(
                    config["custom_data"]["h2_underground"],
                    "data/hydrogen_salt_cavern_potentials.csv",
                    f"resources/{RDIR}salt_cavern_potentials_s{{simpl}}_{{clusters}}.csv",
                )
            },
        ),
        **branch(
            solar_rooftop_enable,
            {
                f"solar_rooftop_layout_{country}": "resources/"
                + RDIR
                + "solar_rooftop/solar_rooftop_layout_elec_s{simpl}_{clusters}_"
                + f"{country}.csv"
                for country in config["countries"]
            },
        ),
        network="networks/"
        + RDIR
        + "elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}.nc",
        costs="resources/" + RDIR + "costs_{planning_horizons}_sec.csv",
        nodal_energy_totals=branch(
            sector_enable["rail_transport"] or sector_enable["agriculture"],
            "resources/"
            + SECDIR
            + "demand/heat/nodal_energy_heat_totals_s{simpl}_{clusters}_{planning_horizons}.csv",
        ),
        clustered_pop_layout="resources/"
        + SECDIR
        + "population_shares/pop_layout_elec_s{simpl}_{clusters}_{planning_horizons}.csv",
        industrial_demand=branch(
            sector_enable["industry"],
            "resources/"
            + SECDIR
            + "demand/industrial_energy_demand_per_node_elec_s{simpl}_{clusters}_{planning_horizons}.csv",
        ),
        energy_totals="resources/" + SECDIR + "energy_totals_{planning_horizons}.csv",
        airports=branch(
            sector_enable["aviation"],
            "resources/" + SECDIR + "airports.csv",
        ),
        ports=branch(sector_enable["shipping"], "resources/" + SECDIR + "ports.csv"),
        biomass_transport_costs="data/temp_hard_coded/biomass_transport_costs.csv",
        shapes_path="resources/"
        + RDIR
        + "bus_regions/regions_onshore_elec_s{simpl}_{clusters}.geojson",
        egs_potentials="resources/"
        + RDIR
        + "egs_potentials{simpl}_{clusters}_{planning_horizons}.csv",
        egs_capacity_factors="resources/"
        + RDIR
        + "egs_capacity_factors{simpl}_{clusters}_{planning_horizons}.csv",
        pipelines=branch(
            config["sector"]["hydrogen"]["network"],
            branch(
                config["custom_data"]["gas_network"],
                "data/custom/pipelines.csv",
                "resources/"
                + SECDIR
                + "gas_networks/gas_network_elec_s{simpl}_{clusters}.csv",
            ),
        ),
    output:
        RESDIR
        + "prenetworks/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}.nc",
    threads: 1
    resources:
        mem_mb=2000,
    benchmark:
        (
            RESDIR
            + "benchmarks/prepare_network/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}"
        )
    script:
        "scripts/prepare_sector_network.py"


rule build_ship_profile:
    params:
        snapshots=config["snapshots"],
        ship_opts=config["export"]["ship"],
        h2export=config["export"]["h2export"],
    output:
        ship_profile="resources/" + SECDIR + "ship_profile.csv",
    script:
        "scripts/build_ship_profile.py"


rule prepare_import:
    params:
        imports_config=config["import"],
        h2import=lambda wildcards: float(wildcards.h2import),
        alternative_clustering=config["cluster_options"]["alternative_clustering"],
        gadm_layer_id=config["build_shape_options"]["gadm_layer_id"],
    input:
        regions_onshore="resources/"
        + RDIR
        + "bus_regions/regions_onshore_elec_s{simpl}_{clusters}.geojson",
        h2_pipeline_import_nodes="resources/"
        + SECDIR
        + "gas_networks/h2_pipeline_import_nodes_elec_s{simpl}_{clusters}.csv",
        export_ports="resources/" + SECDIR + "export_ports.csv",
    output:
        h2_import_nodes="resources/"
        + SECDIR
        + "h2_import_nodes_elec_s{simpl}_{clusters}_{h2import}import.csv",
    script:
        "scripts/prepare_import.py"


if config["import"].get("enable", False):

    rule add_import:
        params:
            imports_config=config["import"],
        input:
            network=RESDIR
            + "prenetworks/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}_{demand}.nc",
            h2_import_nodes="resources/"
            + SECDIR
            + "h2_import_nodes_elec_s{simpl}_{clusters}_{h2import}import.csv",
        output:
            RESDIR
            + "prenetworks/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}_{demand}_{h2import}import.nc",
        script:
            "scripts/add_import.py"


rule add_export:
    params:
        gadm_layer_id=config["build_shape_options"]["gadm_layer_id"],
        alternative_clustering=config["clustering"]["alternative_clustering"],
        store=config["export"]["store"],
        store_capital_costs=config["export"]["store_capital_costs"],
        export_profile=config["export"]["export_profile"],
        export_endogenous=config["export"]["endogenous"],
        endogenous_price=config["export"]["endogenous_price"],
        snapshots=config["snapshots"],
        h2export=config["export"]["h2export"],
        crs=config["crs"],
    input:
        export_ports="resources/" + SECDIR + "export_ports.csv",
        costs="resources/" + RDIR + "costs_{planning_horizons}_sec.csv",
        ship_profile="resources/" + SECDIR + "ship_profile.csv",
        network=RESDIR
        + "prenetworks/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}_{demand}_{h2import}import.nc",
        shapes_path="resources/"
        + RDIR
        + "bus_regions/regions_onshore_elec_s{simpl}_{clusters}.geojson",
    output:
        RESDIR
        + "prenetworks/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}_{demand}_{h2export}export_{h2import}import.nc",
    script:
        "scripts/add_export.py"


rule prepare_transport_data:
    input:
        network="networks/" + RDIR + "elec_s{simpl}_{clusters}.nc",
        energy_totals_name="resources/"
        + SECDIR
        + "energy_totals_{planning_horizons}.csv",
        traffic_data_KFZ="data/emobility/KFZ__count",
        traffic_data_Pkw="data/emobility/Pkw__count",
        transport_name="resources/" + SECDIR + "transport_data.csv",
        clustered_pop_layout="resources/"
        + SECDIR
        + "population_shares/pop_layout_elec_s{simpl}_{clusters}_{planning_horizons}.csv",
        temp_air_total="resources/"
        + SECDIR
        + "temperatures/temp_air_total_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
    output:
        # nodal_energy_totals="resources/nodal_energy_totals_s{simpl}_{clusters}.csv",
        transport="resources/"
        + SECDIR
        + "demand/transport_s{simpl}_{clusters}_{planning_horizons}.csv",
        avail_profile="resources/"
        + SECDIR
        + "pattern_profiles/avail_profile_s{simpl}_{clusters}_{planning_horizons}.csv",
        dsm_profile="resources/"
        + SECDIR
        + "pattern_profiles/dsm_profile_s{simpl}_{clusters}_{planning_horizons}.csv",
        nodal_transport_data="resources/"
        + SECDIR
        + "demand/nodal_transport_data_s{simpl}_{clusters}_{planning_horizons}.csv",
    script:
        "scripts/prepare_transport_data.py"


rule build_cop_profiles:
    params:
        heat_pump_sink_T=config["sector"]["heat_pump_sink_T"],
    input:
        temp_soil_total="resources/"
        + SECDIR
        + "temperatures/temp_soil_total_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
        temp_soil_rural="resources/"
        + SECDIR
        + "temperatures/temp_soil_rural_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
        temp_soil_urban="resources/"
        + SECDIR
        + "temperatures/temp_soil_urban_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
        temp_air_total="resources/"
        + SECDIR
        + "temperatures/temp_air_total_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
        temp_air_rural="resources/"
        + SECDIR
        + "temperatures/temp_air_rural_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
        temp_air_urban="resources/"
        + SECDIR
        + "temperatures/temp_air_urban_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
    output:
        cop_soil_total="resources/"
        + SECDIR
        + "cops/cop_soil_total_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
        cop_soil_rural="resources/"
        + SECDIR
        + "cops/cop_soil_rural_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
        cop_soil_urban="resources/"
        + SECDIR
        + "cops/cop_soil_urban_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
        cop_air_total="resources/"
        + SECDIR
        + "cops/cop_air_total_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
        cop_air_rural="resources/"
        + SECDIR
        + "cops/cop_air_rural_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
        cop_air_urban="resources/"
        + SECDIR
        + "cops/cop_air_urban_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
    resources:
        mem_mb=20000,
    benchmark:
        (
            "benchmarks/"
            + SECDIR
            + "build_cop_profiles/s{simpl}_{clusters}_{planning_horizons}"
        )
    script:
        "scripts/build_cop_profiles.py"


rule prepare_heat_data:
    input:
        network="networks/" + RDIR + "elec_s{simpl}_{clusters}.nc",
        energy_totals_name="resources/"
        + SECDIR
        + "energy_totals_{planning_horizons}.csv",
        clustered_pop_layout="resources/"
        + SECDIR
        + "population_shares/pop_layout_elec_s{simpl}_{clusters}_{planning_horizons}.csv",
        temp_air_total="resources/"
        + SECDIR
        + "temperatures/temp_air_total_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
        cop_soil_total="resources/"
        + SECDIR
        + "cops/cop_soil_total_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
        cop_air_total="resources/"
        + SECDIR
        + "cops/cop_air_total_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
        solar_thermal_total="resources/"
        + SECDIR
        + "demand/heat/solar_thermal_total_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
        heat_demand_total="resources/"
        + SECDIR
        + "demand/heat/heat_demand_total_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
        heat_profile="data/heat_load_profile_BDEW.csv",
    output:
        nodal_energy_totals="resources/"
        + SECDIR
        + "demand/heat/nodal_energy_heat_totals_s{simpl}_{clusters}_{planning_horizons}.csv",
        heat_demand="resources/"
        + SECDIR
        + "demand/heat/heat_demand_s{simpl}_{clusters}_{planning_horizons}.csv",
        ashp_cop="resources/"
        + SECDIR
        + "demand/heat/ashp_cop_s{simpl}_{clusters}_{planning_horizons}.csv",
        gshp_cop="resources/"
        + SECDIR
        + "demand/heat/gshp_cop_s{simpl}_{clusters}_{planning_horizons}.csv",
        solar_thermal="resources/"
        + SECDIR
        + "demand/heat/solar_thermal_s{simpl}_{clusters}_{planning_horizons}.csv",
        district_heat_share="resources/"
        + SECDIR
        + "demand/heat/district_heat_share_s{simpl}_{clusters}_{planning_horizons}.csv",
    script:
        "scripts/prepare_heat_data.py"


rule build_base_energy_totals:
    params:
        space_heat_share=config["sector"]["space_heat_share"],
        update_data=config["demand_data"]["update_data"],
        base_year=config["demand_data"]["base_year"],
        countries=config["countries"],
        shift_coal_to_elec=config["sector"]["coal"]["shift_to_elec"],
    input:
        unsd_paths="data/demand/unsd/paths/Energy_Statistics_Database.xlsx",
    output:
        energy_totals_base="resources/" + SECDIR + "energy_totals_base.csv",
        unsd_export_path=directory("data/demand/unsd/data/"),
    script:
        "scripts/build_base_energy_totals.py"


rule prepare_energy_totals:
    params:
        countries=config["countries"],
        base_year=config["demand_data"]["base_year"],
        sector_options=config["sector"],
        demand_scenario=config["demand_data"]["scenario"],
    input:
        unsd_paths="resources/" + SECDIR + "energy_totals_base.csv",
        efficiency_gains_cagr="data/demand/efficiency_gains_cagr.csv",
        growth_factors_cagr="data/demand/growth_factors_cagr.csv",
        district_heating="data/demand/district_heating.csv",
        fuel_shares="data/demand/fuel_shares.csv",
    output:
        energy_totals="resources/" + SECDIR + "energy_totals_{planning_horizons}.csv",
    script:
        "scripts/prepare_energy_totals.py"


rule build_solar_thermal_profiles:
    params:
        solar_thermal_config=config["sector"]["solar_thermal_collector"],
        snapshots=config["snapshots"],
    input:
        pop_layout_total="resources/"
        + SECDIR
        + "population_shares/pop_layout_total_{planning_horizons}.nc",
        pop_layout_urban="resources/"
        + SECDIR
        + "population_shares/pop_layout_urban_{planning_horizons}.nc",
        pop_layout_rural="resources/"
        + SECDIR
        + "population_shares/pop_layout_rural_{planning_horizons}.nc",
        regions_onshore="resources/"
        + RDIR
        + "bus_regions/regions_onshore_elec_s{simpl}_{clusters}.geojson",
        cutout="cutouts/"
        + CDIR
        + [c["cutout"] for _, c in config["renewable"].items()][0]
        + ".nc",
        # default to first cutout found
    output:
        solar_thermal_total="resources/"
        + SECDIR
        + "demand/heat/solar_thermal_total_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
        solar_thermal_urban="resources/"
        + SECDIR
        + "demand/heat/solar_thermal_urban_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
        solar_thermal_rural="resources/"
        + SECDIR
        + "demand/heat/solar_thermal_rural_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
    resources:
        mem_mb=20000,
    benchmark:
        (
            "benchmarks/"
            + SECDIR
            + "build_solar_thermal_profiles/s{simpl}_{clusters}_{planning_horizons}"
        )
    script:
        "scripts/build_solar_thermal_profiles.py"


rule build_population_layouts:
    params:
        planning_horizons=config["scenario"]["planning_horizons"][0],
    input:
        nuts3_shapes="resources/" + RDIR + "shapes/gadm_shapes.geojson",
        urban_percent="resources/" + SECDIR + "urban_percent.csv",
        cutout="cutouts/"
        + CDIR
        + [c["cutout"] for _, c in config["renewable"].items()][0]
        + ".nc",
        # default to first cutout found
    output:
        pop_layout_total="resources/"
        + SECDIR
        + "population_shares/pop_layout_total_{planning_horizons}.nc",
        pop_layout_urban="resources/"
        + SECDIR
        + "population_shares/pop_layout_urban_{planning_horizons}.nc",
        pop_layout_rural="resources/"
        + SECDIR
        + "population_shares/pop_layout_rural_{planning_horizons}.nc",
        gdp_layout="resources/"
        + SECDIR
        + "gdp_shares/gdp_layout_{planning_horizons}.nc",
    resources:
        mem_mb=20000,
    benchmark:
        ("benchmarks/" + SECDIR + "build_population_layouts_{planning_horizons}")
    threads: 8
    script:
        "scripts/build_population_layouts.py"


rule move_hardcoded_files_temp:
    input:
        "data/temp_hard_coded/energy_totals.csv",
    output:
        "resources/" + SECDIR + "energy_totals.csv",
    shell:
        "cp -a data/temp_hard_coded/. resources"


rule build_clustered_population_layouts:
    input:
        pop_layout_total="resources/"
        + SECDIR
        + "population_shares/pop_layout_total_{planning_horizons}.nc",
        pop_layout_urban="resources/"
        + SECDIR
        + "population_shares/pop_layout_urban_{planning_horizons}.nc",
        pop_layout_rural="resources/"
        + SECDIR
        + "population_shares/pop_layout_rural_{planning_horizons}.nc",
        gdp_layout="resources/"
        + SECDIR
        + "gdp_shares/gdp_layout_{planning_horizons}.nc",
        regions_onshore="resources/"
        + RDIR
        + "bus_regions/regions_onshore_elec_s{simpl}_{clusters}.geojson",
        cutout="cutouts/"
        + CDIR
        + [c["cutout"] for _, c in config["renewable"].items()][0]
        + ".nc",
        # default to first cutout found
    output:
        clustered_pop_layout="resources/"
        + SECDIR
        + "population_shares/pop_layout_elec_s{simpl}_{clusters}_{planning_horizons}.csv",
        clustered_gdp_layout="resources/"
        + SECDIR
        + "gdp_shares/gdp_layout_elec_s{simpl}_{clusters}_{planning_horizons}.csv",
    resources:
        mem_mb=10000,
    benchmark:
        (
            "benchmarks/"
            + SECDIR
            + "build_clustered_population_layouts/s{simpl}_{clusters}_{planning_horizons}"
        )
    script:
        "scripts/build_clustered_population_layouts.py"


rule build_heat_demand:
    params:
        snapshots=config["snapshots"],
    input:
        pop_layout_total="resources/"
        + SECDIR
        + "population_shares/pop_layout_total_{planning_horizons}.nc",
        pop_layout_urban="resources/"
        + SECDIR
        + "population_shares/pop_layout_urban_{planning_horizons}.nc",
        pop_layout_rural="resources/"
        + SECDIR
        + "population_shares/pop_layout_rural_{planning_horizons}.nc",
        regions_onshore="resources/"
        + RDIR
        + "bus_regions/regions_onshore_elec_s{simpl}_{clusters}.geojson",
        cutout="cutouts/"
        + CDIR
        + [c["cutout"] for _, c in config["renewable"].items()][0]
        + ".nc",
        # default to first cutout found
    output:
        heat_demand_urban="resources/"
        + SECDIR
        + "demand/heat/heat_demand_urban_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
        heat_demand_rural="resources/"
        + SECDIR
        + "demand/heat/heat_demand_rural_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
        heat_demand_total="resources/"
        + SECDIR
        + "demand/heat/heat_demand_total_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
    resources:
        mem_mb=20000,
    benchmark:
        (
            "benchmarks/"
            + SECDIR
            + "build_heat_demand/s{simpl}_{clusters}_{planning_horizons}"
        )
    script:
        "scripts/build_heat_demand.py"


rule build_temperature_profiles:
    params:
        snapshots=config["snapshots"],
    input:
        pop_layout_total="resources/"
        + SECDIR
        + "population_shares/pop_layout_total_{planning_horizons}.nc",
        pop_layout_urban="resources/"
        + SECDIR
        + "population_shares/pop_layout_urban_{planning_horizons}.nc",
        pop_layout_rural="resources/"
        + SECDIR
        + "population_shares/pop_layout_rural_{planning_horizons}.nc",
        regions_onshore="resources/"
        + RDIR
        + "bus_regions/regions_onshore_elec_s{simpl}_{clusters}.geojson",
        cutout="cutouts/"
        + CDIR
        + [c["cutout"] for _, c in config["renewable"].items()][0]
        + ".nc",
        # default to first cutout found
    output:
        temp_soil_total="resources/"
        + SECDIR
        + "temperatures/temp_soil_total_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
        temp_soil_rural="resources/"
        + SECDIR
        + "temperatures/temp_soil_rural_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
        temp_soil_urban="resources/"
        + SECDIR
        + "temperatures/temp_soil_urban_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
        temp_air_total="resources/"
        + SECDIR
        + "temperatures/temp_air_total_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
        temp_air_rural="resources/"
        + SECDIR
        + "temperatures/temp_air_rural_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
        temp_air_urban="resources/"
        + SECDIR
        + "temperatures/temp_air_urban_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
    resources:
        mem_mb=20000,
    benchmark:
        (
            "benchmarks/"
            + SECDIR
            + "build_temperature_profiles/s{simpl}_{clusters}_{planning_horizons}"
        )
    script:
        "scripts/build_temperature_profiles.py"


rule copy_config:
    params:
        summary_dir=config["summary_dir"],
        run=run,
    output:
        folder=directory(SDIR + "configs"),
        config=SDIR + "configs/config.yaml",
    threads: 1
    resources:
        mem_mb=1000,
    benchmark:
        SDIR + "benchmarks/copy_config"
    script:
        "scripts/copy_config.py"


if config["foresight"] == "overnight":

    rule solve_sector_network:
        params:
            solving=config["solving"],
            augmented_line_connection=config["augmented_line_connection"],
            policy_config=config["policy_config"],
        input:
            network=RESDIR
            + "prenetworks/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}_{demand}_{h2export}export_{h2import}import.nc",
            costs="resources/" + RDIR + "costs_{planning_horizons}_sec.csv",
            configs=SDIR + "configs/config.yaml",  # included to trigger copy_config rule
            agg_p_nom_minmax=config["electricity"]["agg_p_nom_limits"]["file"],  # ensure the CSV with capacity constraints is copied into the shadow directory (needed on Windows, since shadowed scripts can’t access files outside `input`)
        output:
            RESDIR
            + "postnetworks/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}_{demand}_{h2export}export_{h2import}import.nc",
        shadow:
            "copy-minimal" if os.name == "nt" else "shallow"
        log:
            solver="logs/"
            + SECDIR
            + "solve_network/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}_{demand}_{h2export}export_{h2import}import_solver.log",
            python="logs/"
            + SECDIR
            + "solve_network/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}_{demand}_{h2export}export_{h2import}import_python.log",
            memory="logs/"
            + SECDIR
            + "solve_network/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}_{demand}_{h2export}export_{h2import}import_memory.log",
        threads: 25
        resources:
            mem_mb=config["solving"]["mem"],
        benchmark:
            (
                RESDIR
                + "benchmarks/solve_network/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}_{demand}_{h2export}export_{h2import}import"
            )
        script:
            "scripts/solve_network.py"


rule make_sector_summary:
    params:
        planning_horizons=config["scenario"]["planning_horizons"],
        results_dir=config["results_dir"],
        summary_dir=config["summary_dir"],
        run=run["name"],
        scenario_config=config["scenario"],
        costs_config=config["costs"],
        h2export_qty=config["export"]["h2export"],
        h2import_qty=config["import"]["limit"],
        foresight=config["foresight"],
        ll=config["scenario"]["ll"],
    input:
        networks=expand(
            RESDIR
            + "postnetworks/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}_{demand}_{h2export}export_{h2import}import.nc",
            **config["scenario"],
            **config["costs"],
            **config["export"],
            h2import=config["import"]["limit"],
        ),
        #costs="resources/" + RDIR + "costs_{planning_horizons}_sec.csv",
        costs=expand(
            "resources/" + RDIR + "costs_{planning_horizons}_sec.csv",
            planning_horizons=config["scenario"]["planning_horizons"],
        ),
        plots=expand(
            RESDIR
            + "maps/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}-costs-all_{planning_horizons}_{discountrate}_{demand}_{h2export}export_{h2import}import.pdf",
            **config["scenario"],
            **config["costs"],
            **config["export"],
            h2import=config["import"]["limit"],
        ),
    output:
        nodal_costs=SDIR + "csvs/nodal_costs.csv",
        nodal_capacities=SDIR + "csvs/nodal_capacities.csv",
        nodal_cfs=SDIR + "csvs/nodal_cfs.csv",
        cfs=SDIR + "csvs/cfs.csv",
        costs=SDIR + "csvs/costs.csv",
        capacities=SDIR + "csvs/capacities.csv",
        curtailment=SDIR + "csvs/curtailment.csv",
        energy=SDIR + "csvs/energy.csv",
        supply=SDIR + "csvs/supply.csv",
        supply_energy=SDIR + "csvs/supply_energy.csv",
        prices=SDIR + "csvs/prices.csv",
        weighted_prices=SDIR + "csvs/weighted_prices.csv",
        market_values=SDIR + "csvs/market_values.csv",
        price_statistics=SDIR + "csvs/price_statistics.csv",
        metrics=SDIR + "csvs/metrics.csv",
    threads: 2
    resources:
        mem_mb=10000,
    benchmark:
        SDIR + "benchmarks/make_summary"
    script:
        "scripts/make_summary.py"


rule plot_summary:
    input:
        "results/"
        + RDIR
        + "summaries/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{country}",
    output:
        "results/"
        + RDIR
        + "plots/summary_{summary}_elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{country}.{ext}",
    log:
        "logs/"
        + RDIR
        + "plot_summary/{summary}_elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{country}_{ext}.log",
    script:
        "scripts/plot_summary.py"


rule plot_network:
    params:
        electricity=config["electricity"],
        plotting=config["plotting"],
    input:
        network="results/"
        + RDIR
        + "networks/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}.nc",
        extended_country_shape="resources/"
        + RDIR
        + "shapes/extended_country_shape.geojson",
        tech_costs="resources/" + RDIR + "costs_{planning_horizons}_elec.csv",
    output:
        only_map="results/"
        + RDIR
        + "plots/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}_{attr}.{ext}",
        ext="results/"
        + RDIR
        + "plots/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}_{attr}_ext.{ext}",
    log:
        "logs/"
        + RDIR
        + "plot_network/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}_{attr}_{ext}.log",
    script:
        "scripts/plot_network.py"


rule make_statistics:
    params:
        countries=config["countries"],
        renewable_carriers=config["electricity"]["renewable_carriers"],
        renewable=config["renewable"],
        crs=config["crs"],
        scenario=config["scenario"],
    output:
        stats="results/" + RDIR + "stats.csv",
    threads: 1
    script:
        "scripts/make_statistics.py"


rule plot_sector_network:
    input:
        network=RESDIR
        + "postnetworks/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}_{demand}_{h2export}export_{h2import}import.nc",
    output:
        map=RESDIR
        + "maps/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}-costs-all_{planning_horizons}_{discountrate}_{demand}_{h2export}export_{h2import}import.pdf",
    threads: 2
    resources:
        mem_mb=10000,
    benchmark:
        (
            RESDIR
            + "benchmarks/plot_network/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}_{demand}_{h2export}export_{h2import}import"
        )
    script:
        "scripts/plot_network.py"


rule plot_sector_summary:
    input:
        costs=SDIR + "csvs/costs.csv",
        energy=SDIR + "csvs/energy.csv",
        balances=SDIR + "csvs/supply_energy.csv",
    output:
        costs=SDIR + "graphs/costs.pdf",
        energy=SDIR + "graphs/energy.pdf",
        balances=SDIR + "graphs/balances-energy.pdf",
    threads: 2
    resources:
        mem_mb=10000,
    benchmark:
        SDIR + "benchmarks/plot_summary"
    script:
        "scripts/plot_summary.py"


rule build_industrial_database:
    input:
        ammonia_plants="resources/ammonia_plants.csv",
        steel_raw="data/industry/steel_raw.csv",
        refineries_raw="data/industry/refineries_raw.csv",
        cement_raw="data/industry/SFI-Global-Cement-Database-July-2021.xlsx",
        paper_raw="data/industry/SFI_ALD_Pulp_Paper_Sample_LatAm_Jan_2023.xlsx",
    output:
        industrial_database="resources/industrial_database.csv",
    script:
        "scripts/build_industrial_database.py"


rule prepare_db:
    params:
        tech_colors=config["plotting"]["tech_colors"],
    input:
        network=RESDIR
        + "postnetworks/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}_{demand}_{h2export}export_{h2import}import.nc",
    output:
        db=RESDIR
        + "summaries/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}-costs-all_{planning_horizons}_{discountrate}.csv",
    threads: 2
    resources:
        mem_mb=10000,
    benchmark:
        (
            RESDIR
            + "benchmarks/prepare_db/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}"
        )
    script:
        "scripts/prepare_db.py"


rule build_industrial_distribution_key:  #default data
    params:
        countries=config["countries"],
        gadm_layer_id=config["build_shape_options"]["gadm_layer_id"],
        alternative_clustering=config["clustering"]["alternative_clustering"],
        industry_database=config["custom_data"]["industry_database"],
    input:
        regions_onshore="resources/"
        + RDIR
        + "bus_regions/regions_onshore_elec_s{simpl}_{clusters}.geojson",
        clustered_pop_layout="resources/"
        + SECDIR
        + "population_shares/pop_layout_elec_s{simpl}_{clusters}_{planning_horizons}.csv",
        clustered_gdp_layout="resources/"
        + SECDIR
        + "gdp_shares/gdp_layout_elec_s{simpl}_{clusters}_{planning_horizons}.csv",
        industrial_database="resources/industrial_database.csv",
        shapes_path="resources/"
        + RDIR
        + "bus_regions/regions_onshore_elec_s{simpl}_{clusters}.geojson",
    output:
        industrial_distribution_key="resources/"
        + SECDIR
        + "demand/industrial_distribution_key_elec_s{simpl}_{clusters}_{planning_horizons}.csv",
    threads: 1
    resources:
        mem_mb=1000,
    benchmark:
        (
            "benchmarks/"
            + RDIR
            + "build_industrial_distribution_key_elec_s{simpl}_{clusters}_{planning_horizons}"
        )
    script:
        "scripts/build_industrial_distribution_key.py"


rule build_base_industry_totals:  #default data
    params:
        base_year=config["demand_data"]["base_year"],
        countries=config["countries"],
        other_industries=config["demand_data"]["other_industries"],
        demand_scenario=config["demand_data"]["scenario"],
    input:
        #os.path.dirname(snakemake.input["transactions_path"]) + "/demand/unsd/data/"
        #industrial_production_per_country="data/industrial_production_per_country.csv",
        unsd_export_path="data/demand/unsd/data/",
        energy_totals_base="resources/" + SECDIR + "energy_totals_base.csv",
        transactions_path="data/unsd_transactions.csv",
    output:
        base_industry_totals="resources/"
        + SECDIR
        + "demand/base_industry_totals_{planning_horizons}.csv",
    threads: 1
    resources:
        mem_mb=1000,
    benchmark:
        ("benchmarks/" + SECDIR + "build_base_industry_totals_{planning_horizons}")
    script:
        "scripts/build_base_industry_totals.py"


rule build_industry_demand:  #default data
    params:
        countries=config["countries"],
        industry_demand=config["custom_data"]["industry_demand"],
        demand_scenario=config["demand_data"]["scenario"],
        base_year=config["demand_data"]["base_year"],
        industry_util_factor=config["sector"]["industry_util_factor"],
        aluminium_year=config["demand_data"]["aluminium_year"],
        ammonia_enable=config["sector"]["ammonia"]["enable"],
        ammonia_gas_mwh_per_t=config["sector"]["ammonia"]["gas_MWh_per_tNH3"],
        ammonia_elec_mwh_per_t=config["sector"]["ammonia"]["elec_MWh_per_tNH3"],
        ammonia_year=config["sector"]["ammonia"]["production_year"],
    input:
        industrial_distribution_key="resources/"
        + SECDIR
        + "demand/industrial_distribution_key_elec_s{simpl}_{clusters}_{planning_horizons}.csv",
        #industrial_production_per_country_tomorrow="resources/demand/industrial_production_per_country_tomorrow_{planning_horizons}.csv",
        #industrial_production_per_country="data/industrial_production_per_country.csv",
        base_industry_totals="resources/"
        + SECDIR
        + "demand/base_industry_totals_{planning_horizons}.csv",
        industrial_database="resources/industrial_database.csv",
        ammonia_production="resources/ammonia_production.csv",
        costs="resources/" + RDIR + "costs_{planning_horizons}_sec.csv",
        industry_growth_cagr="data/demand/industry_growth_cagr.csv",
    output:
        industrial_energy_demand_per_node="resources/"
        + SECDIR
        + "demand/industrial_energy_demand_per_node_elec_s{simpl}_{clusters}_{planning_horizons}.csv",
    threads: 1
    resources:
        mem_mb=1000,
    benchmark:
        (
            "benchmarks/"
            + SECDIR
            + "industrial_energy_demand_per_node_elec_s{simpl}_{clusters}_{planning_horizons}.csv"
        )
    script:
        "scripts/build_industry_demand.py"


rule retrieve_us_cities_dataset:
    output:
        us_cities="data/industry/us_cities.csv",
    script:
        "scripts/retrieve_us_cities_dataset.py"


rule retrieve_ammonia_dataset:
    params:
        url_primary=get_datasource_url("ammonia_production_usgs"),
        url_archive=get_datasource_url("ammonia_production_usgs_archive"),
    output:
        usgs_ammonia_dataset="data/industry/USGS_ammonia_dataset.xlsx",
    script:
        "scripts/retrieve_ammonia_dataset.py"


rule retrieve_urban_percent:
    params:
        url_urban_percent=get_datasource_url("pop_total_un"),
    output:
        urban_percent_raw="data/urban_percent_raw.csv",
    script:
        "scripts/retrieve_urban_percent.py"


rule retrieve_airports:
    params:
        url_airports=get_datasource_url("airports"),
        url_runways=get_datasource_url("air_runways"),
    output:
        airports_raw="data/airports_raw.csv",
        runways_raw="data/runways_raw.csv",
    script:
        "scripts/retrieve_airports.py"


rule retrieve_transport_data_input:
    params:
        url_n_vehicles_who=get_datasource_url("n_vehicles_who"),
        url_vehicles_per_capita_wiki=get_datasource_url("vehicles_per_capita_wiki"),
        url_transport_emission_worldbank=get_datasource_url(
            "transport_emission_worldbank"
        ),
    output:
        n_vehicles_raw="data/n_vehicles_raw.csv",
        transport_emissions_raw="data/transport_emissions_raw.csv",
    script:
        "scripts/retrieve_transport_data_input.py"


rule retrieve_industrial_database:
    params:
        url_steel=get_datasource_url("steel_gem"),
        url_refineries=get_datasource_url("refineries"),
    output:
        steel_raw="data/industry/steel_raw.csv",
        refineries_raw="data/industry/refineries_raw.csv",
    script:
        "scripts/retrieve_industrial_database.py"


rule build_ammonia_production:
    input:
        ammonia_plants="data/industry/ammonia_plants.csv",
        us_cities="data/industry/us_cities.csv",
        usgs_ammonia_dataset="data/industry/USGS_ammonia_dataset.xlsx",
    output:
        ammonia_production="resources/ammonia_production.csv",
        ammonia_plants="resources/ammonia_plants.csv",
    threads: 1
    resources:
        mem_mb=1000,
    log:
        RESDIR + "logs/build_ammonia_production.log",
    benchmark:
        RESDIR + "benchmarks/build_ammonia_production"
    script:
        "scripts/build_ammonia_production.py"


rule build_existing_heating_distribution:
    params:
        baseyear=config["scenario"]["planning_horizons"][0],
        sector=config["sector"],
        existing_capacities=config["existing_capacities"],
    input:
        existing_heating="data/existing_infrastructure/existing_heating_raw.csv",
        clustered_pop_layout="resources/"
        + SECDIR
        + "population_shares/pop_layout_elec_s{simpl}_{clusters}_{planning_horizons}.csv",
        clustered_pop_energy_layout="resources/"
        + SECDIR
        + "demand/heat/nodal_energy_heat_totals_s{simpl}_{clusters}_{planning_horizons}.csv",
        #"resources/population_shares/pop_weighted_energy_totals_s{simpl}_{clusters}.csv",
        district_heat_share="resources/"
        + SECDIR
        + "demand/heat/district_heat_share_s{simpl}_{clusters}_{planning_horizons}.csv",
    output:
        existing_heating_distribution="resources/"
        + SECDIR
        + "heating/existing_heating_distribution_s{simpl}_{clusters}_{planning_horizons}.csv",
    threads: 1
    resources:
        mem_mb=2000,
    log:
        RESDIR
        + "logs/build_existing_heating_distribution_s{simpl}_{clusters}_{planning_horizons}.log",
    benchmark:
        RESDIR
        + "benchmarks/build_existing_heating_distribution/s{simpl}_{clusters}_{planning_horizons}"
    script:
        "scripts/build_existing_heating_distribution.py"


if config["foresight"] == "myopic":

    HEAT_BASEYEAR = {
        "cop_soil_total": "resources/"
        + SECDIR
        + "cops/cop_soil_total_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
        "cop_air_total": "resources/"
        + SECDIR
        + "cops/cop_air_total_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
        "existing_heating_distribution": "resources/"
        + SECDIR
        + "heating/existing_heating_distribution_s{simpl}_{clusters}_{planning_horizons}.csv",
    }

    rule add_existing_baseyear:
        params:
            baseyear=config["scenario"]["planning_horizons"][0],
            sector=config["sector"],
            existing_capacities=config["existing_capacities"],
            costs=config["costs"],
        input:
            **branch(sector_enable["heat"], HEAT_BASEYEAR),
            network=RESDIR
            + "prenetworks/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}_export.nc",
            powerplants="resources/" + RDIR + "powerplants.csv",
            busmap_s="resources/" + RDIR + "bus_regions/busmap_elec_s{simpl}.csv",
            busmap="resources/"
            + RDIR
            + "bus_regions/busmap_elec_s{simpl}_{clusters}.csv",
            # clustered_pop_layout="resources/"
            # + SECDIR
            # + "population_shares/pop_layout_elec_s{simpl}_{clusters}_{planning_horizons}.csv",
            costs="resources/" + RDIR + "costs_{planning_horizons}_sec.csv",
        output:
            RESDIR
            + "prenetworks-brownfield/elec_s{simpl}_{clusters}_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}.nc",
        wildcard_constraints:
            # TODO: The first planning_horizon needs to be aligned across scenarios
            # snakemake does not support passing functions to wildcard_constraints
            # reference: https://github.com/snakemake/snakemake/issues/2703
            planning_horizons=config["scenario"]["planning_horizons"][0],  #only applies to baseyear
        threads: 1
        resources:
            mem_mb=2000,
        log:
            RESDIR
            + "logs/add_existing_baseyear_elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}.log",
        benchmark:
            RESDIR
            + "benchmarks/add_existing_baseyear/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}"
        script:
            "scripts/add_existing_baseyear.py"

    def input_profile_tech_brownfield(w):
        return {
            f"profile_{tech}": f"resources/"
            + RDIR
            + "renewable_profiles/profile_{tech}.nc"
            for tech in config["electricity"]["renewable_carriers"]
            if tech != "hydro"
        }

    def solved_previous_horizon(w):
        planning_horizons = config["scenario"]["planning_horizons"]
        i = planning_horizons.index(int(w.planning_horizons))
        planning_horizon_p = str(planning_horizons[i - 1])
        return (
            RESDIR
            + "postnetworks/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_"
            + planning_horizon_p
            + "_{discountrate}.nc"
        )

    rule add_brownfield:
        params:
            H2_retrofit=config["sector"]["hydrogen"],
            H2_retrofit_capacity_per_CH4=config["sector"]["hydrogen"][
                "H2_retrofit_capacity_per_CH4"
            ],
            threshold_capacity=config["existing_capacities"]["threshold_capacity"],
            snapshots=config["snapshots"],
            # drop_leap_day=config["enable"]["drop_leap_day"],
            carriers=config["electricity"]["renewable_carriers"],
        input:
            # unpack(input_profile_tech_brownfield),
            simplify_busmap="resources/" + RDIR + "bus_regions/busmap_elec_s{simpl}.csv",
            cluster_busmap="resources/"
            + RDIR
            + "bus_regions/busmap_elec_s{simpl}_{clusters}.csv",
            network=RESDIR
            + "prenetworks/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}_export.nc",
            network_p=solved_previous_horizon,  #solved network at previous time step
            costs="resources/" + RDIR + "costs_{planning_horizons}_sec.csv",
            cop_soil_total="resources/"
            + SECDIR
            + "cops/cop_soil_total_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
            cop_air_total="resources/"
            + SECDIR
            + "cops/cop_air_total_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
        output:
            RESDIR
            + "prenetworks-brownfield/elec_s{simpl}_{clusters}_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}.nc",
        threads: 4
        resources:
            mem_mb=10000,
        log:
            RESDIR
            + "logs/add_brownfield_elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}.log",
        benchmark:
            (
                RESDIR
                + "benchmarks/add_brownfield/elec_s{simpl}_ec_{clusters}_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}"
            )
        script:
            "./scripts/add_brownfield.py"

    ruleorder: add_existing_baseyear > add_brownfield

    rule solve_network_myopic:
        params:
            solving=config["solving"],
            foresight=config["foresight"],
            planning_horizons=config["scenario"]["planning_horizons"],
            co2_sequestration_potential=config["scenario"].get(
                "co2_sequestration_potential", 200
            ),
            augmented_line_connection=config["augmented_line_connection"],
            policy_config=config["policy_config"],
        input:
            network=RESDIR
            + "prenetworks-brownfield/elec_s{simpl}_{clusters}_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}_{demand}_{h2export}export_{h2import}import.nc",
            costs="resources/" + RDIR + "costs_{planning_horizons}_sec.csv",
            configs=SDIR + "configs/config.yaml",  # included to trigger copy_config rule
            agg_p_nom_minmax=config["electricity"]["agg_p_nom_limits"]["file"],  # ensure the CSV with capacity constraints is copied into the shadow directory (needed on Windows, since shadowed scripts can’t access files outside `input`)
        output:
            network=RESDIR
            + "postnetworks/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}_{demand}_{h2export}export_{h2import}import.nc",
            # config=RESDIR
            # + "configs/config.elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}.yaml",
        shadow:
            "copy-minimal" if os.name == "nt" else "shallow"
        log:
            solver="logs/"
            + SECDIR
            + "solve_network/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}_{demand}_{h2export}export_{h2import}import_solver.log",
            python="logs/"
            + SECDIR
            + "solve_network/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}_{demand}_{h2export}export_{h2import}import_python.log",
            memory="logs/"
            + SECDIR
            + "solve_network/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}_{demand}_{h2export}export_{h2import}import_memory.log",
        threads: 25
        resources:
            mem_mb=config["solving"]["mem"],
        benchmark:
            (
                RESDIR
                + "benchmarks/solve_network/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}_{demand}_{h2export}export_{h2import}import"
            )
        script:
            "./scripts/solve_network.py"

    rule solve_sector_networks_myopic:
        input:
            networks=expand(
                RESDIR
                + "postnetworks/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{sopts}_{planning_horizons}_{discountrate}_{demand}_{h2export}export_{h2import}import.nc",
                **config["scenario"],
                **config["costs"],
            ),


rule retrieve_egs_data:
    input:
        egs_gz=HTTP.remote(
            "https://data.mendeley.com/public-files/datasets/sbs8k66bwf/files/657dccad-dec5-487d-b8aa-86a8d4cb323d/file_downloaded",
            keep_local=True,
        ),
    output:
        #egs_dir=directory("data/egs_data"),
        egs_file="data/egs_data/egs_input_dataset.csv",
    run:
        output_file = Path(output.egs_file)
        output_file.parent.mkdir(parents=True, exist_ok=True)

        with gzip.open(str(input.egs_gz), "rb") as f_in:
            with open(output_file, "wb") as f_out:
                shutil.copyfileobj(f_in, f_out)
                # unpack_archive(str(input.egs_zip),output["egs_dir"])
                # shell("mv data/egs_data/allPlacements_POL-lowV2_Doublette_xED8.csv {output.egs_file}")




rule build_egs_potentials:
    params:
        countries=config["countries"],
        sector=config["sector"],
        snapshots=config["snapshots"],
    input:
        egs_input="data/egs_data/egs_input_dataset.csv",
        regions="resources/"
        + RDIR
        + "bus_regions/regions_onshore_elec_s{simpl}_{clusters}.geojson",
        temp_air_total="resources/"
        + SECDIR
        + "temperatures/temp_air_total_elec_s{simpl}_{clusters}_{planning_horizons}.nc",
    output:
        egs_potentials="resources/"
        + RDIR
        + "egs_potentials{simpl}_{clusters}_{planning_horizons}.csv",
        egs_capacity_factors="resources/"
        + RDIR
        + "egs_capacity_factors{simpl}_{clusters}_{planning_horizons}.csv",
    threads: 1
    resources:
        mem_mb=2000,
    script:
        "scripts/build_egs_potentials.py"


rule run_scenario:
    input:
        diff_config="configs/scenarios/config.{scenario_name}.yaml",
    output:
        touchfile=touch("results/{scenario_name}/scenario.done"),
        copyconfig="results/{scenario_name}/config.yaml",
    threads: 1
    resources:
        mem_mb=5000,
    run:
        from subprocess import run
        import yaml
        from build_test_configs import create_test_config

        # get base configuration file from diff config
        with open(input.diff_config) as f:
            base_config_path = (
                yaml.full_load(f)
                .get("run", {})
                .get("base_config", "config.default.yaml")
            )
            # Ensure the scenario name matches the name of the configuration
        create_test_config(
            input.diff_config,
            {"run": {"name": wildcards.scenario_name}},
            input.diff_config,
        )
        # merge the default config file with the difference
        create_test_config(base_config_path, input.diff_config, "config.yaml")
        run(
            "snakemake -j all solve_all_networks --rerun-incomplete",
            shell=True,
            check=not config["run"]["allow_scenario_failure"],
        )
        run(
            "snakemake -j1 make_statistics --force",
            shell=True,
            check=not config["run"]["allow_scenario_failure"],
        )
        copyfile("config.yaml", output.copyconfig)


rule run_all_scenarios:
    input:
        expand(
            "results/{scenario_name}/scenario.done",
            scenario_name=[
                c.stem.replace("config.", "")
                for c in Path("configs/scenarios").glob("config.*.yaml")
            ],
        ),
