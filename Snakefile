# SPDX-FileCopyrightText:  PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later

import os
import sys
import warnings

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
    cutout_overwrite_guard,
    get_datasource_url,
    get_last_commit_message,
    memory,
    migrate_config,
    update_cutout_config,
)
from build_demand_profiles import get_load_paths_gegis
from cost_year import read_available_cost_years, resolve_cost_year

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

if not config["enable"].get("retrieve_cost_data", True) and isinstance(
    config["costs"].get("year_selection"), dict
):
    print(
        "WARNING: costs.year_selection mapping is ignored when "
        "enable.retrieve_cost_data is false; data/costs.csv is used "
        "for all planning horizons.",
        file=sys.stderr,
    )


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


def get_available_cost_years():
    metadata = checkpoints.retrieve_technology_data_config.get().output[0]
    return read_available_cost_years(metadata)


def get_configured_cost_year(planning_horizon):
    selection = config["costs"].get("year_selection", "closest")
    retrieve_cost_data = config["enable"].get("retrieve_cost_data", True)

    available_years = None

    if selection == "closest" and retrieve_cost_data:
        available_years = get_available_cost_years()

    return resolve_cost_year(
        planning_horizon,
        costs=config["costs"],
        retrieve_cost_data=retrieve_cost_data,
        available_years=available_years,
    )


def get_raw_cost_file(wildcards):
    if not config["enable"].get("retrieve_cost_data", True):
        return "data/costs.csv"

    year = get_configured_cost_year(wildcards.planning_horizons)

    return f"resources/{RDIR}costs_{year}.csv"


ATLITE_NPROCESSES = config["atlite"].get("nprocesses", 4)

# input function aborting build/retrieve_cutout if the cutout file already exists
terminate_if_cutout_exists = cutout_overwrite_guard(CDIR, config["tutorial"])


wildcard_constraints:
    simpl="[a-zA-Z0-9]*|all",
    clusters="[0-9]+(m|flex)?|all|min",
    ll=r"(v|c|l)([0-9\.]+|opt|all)|all",
    opts=r"[-+a-zA-Z0-9\.]*",
    unc=r"[-+a-zA-Z0-9\.]*",
    sopts=r"[-+a-zA-Z0-9\.\s]*",
    discountrate=r"[-+a-zA-Z0-9\.\s]*",
    planning_horizons="20[2-9][0-9]|2100",
    scope="elec|sec",  # process_cost_data: costs_{year}_{scope}.csv (elec=electricity, sec=sector)
#
# Fix for pre-commit snakefmt linting to induce error
# fmt: off
for include_rule in config.get("custom_rules", []):
    include: include_rule
# fmt: on
include: "rules/retrieve.smk"
include: "rules/build_electricity.smk"
include: "rules/build_sector.smk"
include: "rules/solve.smk"
include: "rules/postprocess.smk"


rule clean:
    run:
        shell(
            "snakemake -j 1 solve_all_networks --delete-all-output || "
            "snakemake -j 1 solve_all_networks_monte --delete-all-output"
        )
        shell("snakemake -j 1 run_all_scenarios --delete-all-output")
