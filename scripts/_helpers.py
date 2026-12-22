# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText:  PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later

# -*- coding: utf-8 -*-

"""
Shared utility functions used across the PyPSA-Earth workflow.

This module collects small, reusable helpers that are imported as ``_helpers``
by many of the ``scripts/*.py`` rule scripts rather than belonging to a single
rule. It is not meant to be run as a standalone Snakemake rule. The helpers are
grouped roughly as follows:

- **Configuration and logging**: ``check_config_version``,
  ``migrate_config``, ``resolve_weather_configuration``,
  ``validate_cutout_configuration``,  ``update_cutout_config``,
  ``copy_default_files``, ``create_logger``,
  ``configure_logging``, ``handle_exception``, ``read_osm_config``,
  ``update_config_dictionary``.
- **Network aggregation**: ``update_p_nom_max``, ``aggregate_p_nom``,
  ``aggregate_p``, ``aggregate_e_nom``, ``aggregate_p_curtailed``,
  ``aggregate_costs``, ``create_network_topology``.
- **Country handling**: ``two_2_three_digits_country``,
  ``three_2_two_digits_country``, ``country_name_2_two_digits``,
  ``two_digits_2_name_country``, ``create_country_list``, ``get_country``,
  ``add_transform_iso3``.
- **I/O helpers**: ``read_csv_nafix``, ``to_csv_nafix``, ``save_to_geojson``,
  ``read_geojson``, ``download_GADM``, ``content_retrieve``,
  ``progress_retrieve``.
- **Snakemake helpers**: ``mock_snakemake``, ``get_aggregation_strategies``.
- **Sector-coupling helpers**: ``get_conv_factors``, ``aggregate_fuels``,
  ``rename_techs``, ``safe_divide``.
"""

import io
import logging
import os
import re
import shutil
import subprocess
import sys
import time
import warnings
import zipfile
from collections.abc import Callable, Iterable, Sequence
from pathlib import Path
from types import TracebackType
from typing import Any

import country_converter as coco
import geopandas as gpd
import numpy as np
import pandas as pd
import pypsa
import requests
import yaml
from currency_converter import CurrencyConverter
from fake_useragent import UserAgent

PYPSA_V1 = bool(re.match(r"^1\.\d", pypsa.__version__))

logger = logging.getLogger(__name__)

currency_converter = CurrencyConverter(
    fallback_on_missing_rate=True,
    fallback_on_wrong_date=True,
)

# list of recognised nan values (NA and na excluded as may be confused with Namibia 2-letter country code)
NA_VALUES = ["NULL", "", "N/A", "NAN", "NaN", "nan", "Nan", "n/a", "null"]

REGION_COLS = ["geometry", "name", "x", "y", "country"]

# filename of the regions definition config file
REGIONS_CONFIG = "regions_definition_config.yaml"

# prefix when running pypsa-earth rules in different directories (if running in pypsa-earth as subworkflow)
BASE_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), os.pardir))

# absolute path to config.default.yaml
CONFIG_DEFAULT_PATH = os.path.join(BASE_DIR, "config.default.yaml")

# absolute path to configs/datasources_url_map.yaml
YAML_INVENTORY_PATH = os.path.join(BASE_DIR, "configs", "datasources_url_map.yaml")


def get_datasource_url(dataset_name: str, yaml_path: str = YAML_INVENTORY_PATH) -> str:
    """
    Map a dataset dataset_name into a corersponding URL.

    Parameters
    ----------
    dataset_name : str
        The dataset's "name" key in the yaml inventory.
    yaml_path : str
        Path to the yaml inventory.

    Returns
    -------
    str
        A url string for a requested dataset.
    """
    with open(yaml_path) as f:
        dataset_url = {s["name"]: s["url"] for s in yaml.safe_load(f)["source"]}

    if dataset_name not in dataset_url:
        raise KeyError(f"No entry named '{dataset_name}' found in {yaml_path}")

    return dataset_url[dataset_name]


def check_config_version(config: dict, fp_config: str = CONFIG_DEFAULT_PATH) -> None:
    """
    Check that a version of the local config.yaml matches to the actual config
    version as defined in config.default.yaml.
    """

    # using snakemake capabilities to deal with yanl configs
    with open(fp_config, "r") as f:
        actual_config = yaml.safe_load(f)
    actual_config_version = actual_config.get("version")

    current_config_version = config.get("version")

    if actual_config_version != current_config_version:
        logger.error(
            f"The current version of 'config.yaml' doesn't match to the code version:\n\r"
            f" {current_config_version} provided, {actual_config_version} expected.\n\r"
            f"That can lead to weird errors during execution of the workflow.\n\r"
            f"Please update 'config.yaml' according to 'config.default.yaml.'\n\r"
            "If issues persist, consider to update the environment to the latest version."
        )


_CO2_BUDGET_BASE_VALUE = {
    "co2limit": "limit",
    "co2base": "base",
    "absolute": "absolute",
}

# Deprecated config keys — remove entries when bumping ``version`` in
# config.default.yaml (after one release so users had time to update config.yaml).

# Simple key moves: add one (old_path, new_path) tuple per rename.
CONFIG_MIGRATIONS = [
    ("electricity.co2limit", "co2.limit"),
    ("electricity.co2base", "co2.base"),
    ("electricity.automatic_emission", "co2.automatic_emission.enable"),
    ("electricity.automatic_emission_base_year", "co2.automatic_emission.base_year"),
    ("costs.emission_prices.co2", "co2.emission_price"),
    ("co2_budget.enable", "co2.budget.enable"),
    ("co2_budget.override_co2opt", "co2.budget.override_co2opt"),
    ("co2_budget.year", "co2.budget.year"),
    ("sector.solar_cf_correction", "sector.solar_thermal_collector.cf_correction"),
    ("solar_thermal.clearsky_model", "sector.solar_thermal_collector.clearsky_model"),
    ("solar_thermal.orientation", "sector.solar_thermal_collector.orientation"),
    ("clean_osm_data_options", "osm.clean_osm_data"),
    ("build_osm_network", "osm.build_osm_network"),
    ("cluster_options", "clustering"),
]


# Legacy network carrier names, also used to alias source technology costs.
# "hydro" remains the umbrella renewable technology outside carrier selections.
HYDRO_CARRIER_ALIASES = {"ror": "run_of_river", "hydro": "reservoir"}


def _parse_config_path(path: str) -> list[str]:
    """Return a dot-separated config key path as a list of nested keys."""
    return path.split(".")


def _get_nested(mapping: dict[str, Any], path: str) -> Any | None:
    """Return the value at ``path``, or ``None`` if any segment is missing."""
    current: Any = mapping
    for key in _parse_config_path(path):
        if not isinstance(current, dict) or key not in current:
            return None
        current = current[key]
    return current


def _has_nested(mapping: dict[str, Any], path: str) -> bool:
    """Return whether all segments of ``path`` exist in ``mapping``."""
    current: Any = mapping
    for key in _parse_config_path(path):
        if not isinstance(current, dict) or key not in current:
            return False
        current = current[key]
    return True


def _set_nested(mapping: dict[str, Any], path: str, value: Any) -> None:
    """Set ``value`` at ``path``, creating parent dicts as needed."""
    keys = _parse_config_path(path)
    current = mapping
    for key in keys[:-1]:
        if key not in current or not isinstance(current[key], dict):
            current[key] = {}
        current = current[key]
    current[keys[-1]] = value


def _deep_merge_dicts(base: dict[str, Any], override: dict[str, Any]) -> dict[str, Any]:
    """Recursively merge ``override`` into ``base`` and return the result.

    Keys present only in ``base`` are kept. Keys present in both that are
    themselves dicts are merged recursively. Any other key in ``override``
    replaces the value in ``base``.
    """
    merged = dict(base)
    for key, value in override.items():
        if key in merged and isinstance(merged[key], dict) and isinstance(value, dict):
            merged[key] = _deep_merge_dicts(merged[key], value)
        else:
            merged[key] = value
    return merged


def _migrate_simple_keys(
    config: dict[str, Any],
    migrations: Sequence[tuple[str, str]],
    warn: Callable[[str, str], None],
) -> None:
    """Copy each deprecated key to its new path.

    A user's config typically only overrides a few keys of a renamed
    section (e.g. ``cluster_options.simplify_network`` with just one or two
    thresholds set), while the new path already holds the full defaults from
    ``config.default.yaml``. If both values are dicts, they are deep-merged
    so those untouched defaults survive; otherwise the old value simply
    replaces the new one, as before.
    """
    for old_path, new_path in migrations:
        if not _has_nested(config, old_path):
            continue
        old_value = _get_nested(config, old_path)
        new_value = _get_nested(config, new_path)
        if isinstance(old_value, dict) and isinstance(new_value, dict):
            old_value = _deep_merge_dicts(new_value, old_value)
        _set_nested(config, new_path, old_value)
        warn(old_path, new_path)


def _require_single_value(path: str, value: Any) -> Any:
    """Return a scalar config value; reject multi-value lists from former wildcards.

    A one-element list/tuple is unwrapped (legacy ``scenario.demand: ["AB"]`` /
    ``export.h2export: [10]``). Multiple values raise ``ValueError``: these keys
    are no longer wildcards and cannot be swept in one run.
    """
    if isinstance(value, (list, tuple)):
        if len(value) != 1:
            raise ValueError(
                f"'{path}' must be a single value (got {list(value)!r}). "
                f"The former {{{path.split('.')[-1]}}} wildcard was removed; "
                "run separate configs or set run.name for each scenario."
            )
        return value[0]
    return value


def _migrate_demand_and_h2export(
    config: dict[str, Any], warn: Callable[[str, str], None]
) -> None:
    """Migrate former ``{demand}`` / ``{h2export}`` wildcards to plain params.

    ``scenario.demand`` moves to ``demand_data.scenario`` and is removed from
    ``scenario`` so ``expand(**config["scenario"])`` no longer iterates a dead
    wildcard. One-element legacy lists are unwrapped to scalars; multiple values
    raise ``ValueError`` (these are no longer expandable wildcards).
    """
    scenario = config.get("scenario")
    if isinstance(scenario, dict) and "demand" in scenario:
        raw = scenario.pop("demand")
        demand = _require_single_value("scenario.demand", raw)
        _set_nested(config, "demand_data.scenario", demand)
        warn("scenario.demand", "demand_data.scenario")

    export = config.get("export")
    if isinstance(export, dict) and "h2export" in export:
        raw = export["h2export"]
        was_list = isinstance(raw, (list, tuple))
        export["h2export"] = _require_single_value("export.h2export", raw)
        if was_list:
            warn("export.h2export (list)", "export.h2export (scalar)")

    # Validate new-style key (not covered by the scenario.demand migration above).
    demand_data = config.get("demand_data")
    if isinstance(demand_data, dict) and "scenario" in demand_data:
        demand_data["scenario"] = _require_single_value(
            "demand_data.scenario", demand_data["scenario"]
        )


def _migrate_co2_budget_base_value(
    config: dict[str, Any], warn: Callable[[str, str], None]
) -> None:
    """Migrate ``co2_budget.co2base_value`` to ``co2.budget.base_value``.

    Renames legacy selector strings (e.g. ``co2limit`` → ``limit``); other
    values (``absolute``, floats) are copied unchanged.
    """
    co2_budget = config.get("co2_budget")
    if not isinstance(co2_budget, dict) or "co2base_value" not in co2_budget:
        return

    base_value = co2_budget["co2base_value"]
    _set_nested(
        config,
        "co2.budget.base_value",
        _CO2_BUDGET_BASE_VALUE.get(base_value, base_value),
    )
    warn("co2_budget.co2base_value", "co2.budget.base_value")


def _migrate_solar_thermal_enable(
    config: dict[str, Any], warn: Callable[[str, str], None]
) -> None:
    """Copy legacy ``sector.solar_thermal`` bool to ``sector.solar_thermal_collector.enable``.

    The new collector settings use a separate config key, so the legacy bool no
    longer replaces the default dict during Snakemake config merging.
    """
    sector = config.get("sector", {})
    if not isinstance(sector.get("solar_thermal"), bool):
        return

    _set_nested(
        config,
        "sector.solar_thermal_collector.enable",
        sector["solar_thermal"],
    )
    warn("sector.solar_thermal", "sector.solar_thermal_collector.enable")


def _migrate_costs_year(
    config: dict[str, Any], warn: Callable[[str, str], None]
) -> None:
    """Drop the removed ``costs.year``.

    The cost year now follows ``scenario.planning_horizons``, so a ``costs.year``
    left in a user config would otherwise be silently ignored.
    """
    costs = config.get("costs")
    if not isinstance(costs, dict) or "year" not in costs:
        return

    costs.pop("year")
    warn("costs.year", "scenario.planning_horizons")


def _migrate_line_type_mappings(
    config: dict[str, Any],
    warn: Callable[[str, str], None],
) -> None:
    """Move legacy voltage mappings under the ``default`` key."""
    lines = config.get("lines")
    if not isinstance(lines, dict):
        return

    for key in ("ac_types", "dc_types"):
        mappings = lines.get(key)
        if not isinstance(mappings, dict):
            continue

        legacy_mapping = {
            voltage: line_type
            for voltage, line_type in mappings.items()
            if not isinstance(line_type, dict)
        }

        if not legacy_mapping:
            continue

        migrated_mappings = {
            name: mapping
            for name, mapping in mappings.items()
            if isinstance(mapping, dict)
        }
        migrated_mappings["default"] = legacy_mapping

        lines[key] = migrated_mappings
        warn(f"lines.{key}", f"lines.{key}.default")


def _migrate_custom_powerplants_method(
    config: dict[str, Any], warn: Callable[[str, str], None]
) -> None:
    """Move a legacy scalar ``electricity.custom_powerplants`` under ``method``.

    The option used to be a single value (``false``, ``merge`` or ``replace``).
    It is now a dict with ``filepaths`` and ``method``, so the old value is moved
    to ``method`` and ``filepaths`` is set to ``data/custom_powerplants.csv``.
    """
    electricity = config.get("electricity")
    if not isinstance(electricity, dict):
        return

    method = electricity.get("custom_powerplants")
    if isinstance(method, dict) or "custom_powerplants" not in electricity:
        return

    electricity["custom_powerplants"] = {
        "filepaths": ["data/custom_powerplants.csv"],
        "method": method,
    }
    warn(
        "electricity.custom_powerplants: " + str(method),
        "electricity.custom_powerplants.method: " + str(method),
    )


def _migrate_hydro_carriers(
    config: dict[str, Any], warn: Callable[[str, str], None]
) -> None:
    """Migrate carrier selections without renaming the umbrella hydro technology."""
    for path in (
        "renewable.hydro.carriers",
        "policy_config.hydrogen.temporal_matching_carriers",
        "clustering.simplify_network.exclude_carriers",
        "clustering.cluster_network.exclude_carriers",
        "plotting.vre_techs",
        "plotting.renewable_storage_techs",
        "plotting.storage_techs",
    ):
        carriers = _get_nested(config, path)
        if isinstance(carriers, list):
            migrated = [
                HYDRO_CARRIER_ALIASES.get(carrier, carrier) for carrier in carriers
            ]
            if migrated != carriers:
                migrated = list(dict.fromkeys(migrated))
                _set_nested(config, path, migrated)
                warn(f"{path}: {carriers}", f"{path}: {migrated}")

    # The merged config already contains canonical defaults, so legacy user
    # overrides take precedence, as with other config migrations.
    for path in ("plotting.tech_colors", "plotting.nice_names"):
        mapping = _get_nested(config, path)
        if isinstance(mapping, dict):
            for old, new in HYDRO_CARRIER_ALIASES.items():
                if old in mapping:
                    mapping[new] = mapping.pop(old)
                    warn(f"{path}.{old}", f"{path}.{new}")

    for path in (
        "clustering.simplify_network.feature",
        "clustering.cluster_network.feature",
    ):
        feature = _get_nested(config, path)
        if isinstance(feature, str):
            carriers, sep, mode = feature.rpartition("-")
            if sep:
                migrated = (
                    "+".join(
                        HYDRO_CARRIER_ALIASES.get(carrier, carrier)
                        for carrier in carriers.split("+")
                    )
                    + sep
                    + mode
                )
                if migrated != feature:
                    _set_nested(config, path, migrated)
                    warn(f"{path}: {feature}", f"{path}: {migrated}")


def migrate_config(
    config: dict[str, Any],
    migrations: Sequence[tuple[str, str]] | None = None,
) -> dict[str, Any]:
    """Migrate deprecated config keys to the consolidated layout.

    When a deprecated key is present, its value is copied to the new path in
    the merged config dict. All other keys are left as already merged by
    Snakemake (defaults from ``config.default.yaml`` plus user overrides).

    Simple renames (including whole option dicts such as OSM settings) are listed
    in ``CONFIG_MIGRATIONS``. Special handlers cover ``co2_budget.co2base_value``
    (renames values, not just paths), ``sector.solar_thermal`` when it is still
    a legacy bool flag and the former ``{demand}`` / ``{h2export}`` wildcards
    (``scenario.demand`` → ``demand_data.scenario``, list ``export.h2export`` →
    scalar), and legacy ``lines.ac_types`` and ``lines.dc_types`` voltage
    mappings, which are moved under their respective ``default`` keys. A legacy
    scalar ``electricity.custom_powerplants`` becomes its ``method``. The removed
    ``costs.year`` is dropped with a warning, as the cost year now follows
    ``scenario.planning_horizons``. Legacy hydropower carrier names are migrated
    in carrier selections, clustering features and plotting settings.

    Parameters
    ----------
    config : dict
        Snakemake configuration dictionary (updated in place).
    migrations : list of (old_path, new_path), optional
        Dot-separated paths. Defaults to ``CONFIG_MIGRATIONS``.

    Returns
    -------
    dict
        The updated configuration dictionary.
    """

    def _warn(old: str, new: str) -> None:
        warnings.warn(
            f"'{old}' is deprecated, use '{new}' instead.",
            FutureWarning,
            stacklevel=2,
        )

    _migrate_line_type_mappings(config, _warn)
    _migrate_custom_powerplants_method(config, _warn)
    _migrate_costs_year(config, _warn)
    _migrate_solar_thermal_enable(config, _warn)
    _migrate_co2_budget_base_value(config, _warn)
    _migrate_demand_and_h2export(config, _warn)
    _migrate_simple_keys(config, migrations or CONFIG_MIGRATIONS, _warn)

    _migrate_hydro_carriers(config, _warn)

    return config


def resolve_weather_configuration(config: dict) -> dict:
    """
    Resolve demand weather year and optional automatic cutout naming.

    Snapshot dates are preserved. The demand weather year and default
    cutout can independently be derived from snapshots. Explicit cutout
    names and definitions are preserved.

    Parameters
    ----------
    config : dict
        Workflow configuration dictionary.

    Returns
    -------
    dict
        Updated configuration dictionary.
    """
    load_options = config["load_options"]
    atlite_config = config["atlite"]
    configured_year = load_options["weather_year"]
    derive_load_year = configured_year == "derive_from_snapshots"
    default_cutout = atlite_config["default"]
    cutouts = atlite_config["cutouts"]
    derive_cutout = "{year}" in default_cutout or "{module}" in default_cutout

    if derive_load_year or derive_cutout:
        start = pd.Timestamp(config["snapshots"]["start"])
        end = pd.Timestamp(config["snapshots"]["end"])

        snapshot_year = start.year
        next_year = pd.Timestamp(year=snapshot_year + 1, month=1, day=1, tz=start.tz)
        if end > next_year or (
            end == next_year
            and config["snapshots"].get("inclusive", "left") in ("both", "right")
        ):
            raise ValueError(
                "Automatic weather-year selection requires snapshots within a single "
                "calendar year. January 1 of the following year is allowed "
                "only as an exclusive end boundary."
            )

    load_source = load_options["source"]
    if load_source == "ssp":
        warnings.warn(
            "Load source 'ssp' is deprecated; use 'gegis' instead.",
            FutureWarning,
            stacklevel=2,
        )
        load_source = load_options["source"] = "gegis"

    if derive_load_year:
        weather_year = snapshot_year
    elif isinstance(configured_year, int) and not isinstance(configured_year, bool):
        weather_year = configured_year
    elif load_source == "gegis" and isinstance(configured_year, str):
        if re.fullmatch(r"[0-9]{4}", configured_year):
            weather_year = int(configured_year)
        elif re.fullmatch(r"[^/\\]+_custom", configured_year):
            weather_year = configured_year
        else:
            raise ValueError(f"Invalid GEGIS weather year {configured_year!r}.")
    else:
        raise TypeError(
            "`load_options.weather_year` must be an integer or "
            f"'derive_from_snapshots', received {configured_year!r}."
        )

    if load_source == "gegis":
        if isinstance(weather_year, int) and weather_year not in {2011, 2013, 2018}:
            raise ValueError(
                f"Weather year {weather_year} is not available for the GEGIS "
                "load source. Supported bundled years are 2011, 2013, and 2018. "
                "Use a custom demand folder with a '_custom' suffix for other data."
            )
    elif load_source == "demcast":
        if not 2000 <= weather_year <= 2025:
            raise ValueError(
                f"Weather year {weather_year} is not available for the "
                "DemandCast load source. Supported years range from 2000 to 2025 "
                "(2025 is available for 91 countries)."
            )
    else:
        raise ValueError(
            f"Unknown load source {load_source!r}. Expected `gegis` or `demcast`."
        )

    load_options["weather_year"] = weather_year

    if derive_cutout:
        cutout_config = cutouts.pop(default_cutout)
        cutout_name = default_cutout.format(
            year=snapshot_year, module=cutout_config["module"]
        )

        # Explicit settings override the template while inheriting its defaults.
        cutouts[cutout_name] = cutout_config | cutouts.get(cutout_name, {})
        atlite_config["default"] = cutout_name
        for technology in config.get("renewable", {}).values():
            if technology.get("cutout") == default_cutout:
                technology["cutout"] = cutout_name

    return config


def validate_cutout_configuration(config: dict) -> dict:
    """
    Validate how the resolved weather cutout is obtained.

    Log when a renewable technology uses a cutout that is also available
    for retrieval. The retrieval rule validates the requested name and
    geographic coverage when it is actually needed.

    Parameters
    ----------
    config : dict
        Workflow configuration dictionary.

    Returns
    -------
    dict
        Unchanged configuration dictionary.
    """
    if not config["enable"].get("build_cutout", False):
        return config

    prebuilt_cutouts = {
        Path(output).stem
        for bundle in config["databundles"].values()
        if bundle.get("category") == "cutouts"
        and bundle.get("tutorial", False) == config.get("tutorial", False)
        for output in bundle.get("output", [])
        if Path(output).suffix == ".nc"
    }
    for cutout_name in sorted(
        {tech["cutout"] for tech in config["renewable"].values()} & prebuilt_cutouts
    ):
        logger.info(
            "The requested cutout %s is also available for retrieval; "
            "building it locally is enabled.",
            cutout_name,
        )

    return config


def update_cutout_config(config: dict) -> dict:
    """
    Replace ``cutout: auto`` entries with the resolved default cutout.

    Parameters
    ----------
    config : dict
        Workflow configuration dictionary.

    Returns
    -------
    dict
        Updated configuration dictionary.
    """
    cutout_default = config["atlite"]["default"]

    for tech in config["renewable"]:
        cutout_res = config["renewable"][tech]["cutout"]

        if cutout_res != "auto":
            continue

        config["renewable"][tech]["cutout"] = cutout_default

    return config


def handle_exception(
    exc_type: type[BaseException],
    exc_value: BaseException,
    exc_traceback: TracebackType | None,
) -> None:
    """
    Customise errors traceback.
    """
    tb = exc_traceback
    while tb.tb_next:
        tb = tb.tb_next
    flname = tb.tb_frame.f_globals.get("__file__")
    funcname = tb.tb_frame.f_code.co_name

    if issubclass(exc_type, KeyboardInterrupt):
        logger.error(
            "Manual interruption %r, function %r: %s",
            flname,
            funcname,
            exc_value,
        )
    else:
        logger.error(
            "An error happened in module %r, function %r: %s",
            flname,
            funcname,
            exc_value,
            exc_info=(exc_type, exc_value, exc_traceback),
        )


def copy_default_files() -> None:
    """
    Create a minimal ``config.yaml`` next to ``config.default.yaml`` if missing.

    If no ``config.yaml`` exists in the repository root, write a small
    placeholder file instructing the user to add only the entries that differ
    from ``config.default.yaml``.
    """
    fn = Path(os.path.join(BASE_DIR, "config.yaml"))
    if not fn.exists():
        fn.write_text(
            "# Write down config entries differing from config.default.yaml\n\nrun: {}"
        )


def create_logger(logger_name: str, level: int = logging.INFO) -> logging.Logger:
    """
    Create a logger for a module and adds a hook needed to capture in logs
    traceback from exceptions emerging during the workflow.
    """
    logger = logging.getLogger(logger_name)
    sys.excepthook = handle_exception
    return logger


def read_osm_config(*args: str):
    """
    Read values from the regions config file based on provided key arguments.

    Parameters
    ----------
    *args : str
        One or more key arguments corresponding to the values to retrieve
        from the config file. Typical arguments include "world_iso",
        "continent_regions", "iso_to_geofk_dict", and "osm_clean_columns".

    Returns
    -------
    tuple or str or dict
        If a single key is provided, returns the corresponding value from the
        regions config file. If multiple keys are provided, returns a tuple
        containing values corresponding to the provided keys.

    Examples
    --------
    >>> values = read_osm_config("key1", "key2")
    >>> print(values)
    ('value1', 'value2')

    >>> world_iso = read_osm_config("world_iso")
    >>> print(world_iso)
    {"Africa": {"DZ": "algeria", ...}, ...}
    """
    if "__file__" in globals():
        base_folder = os.path.dirname(__file__)
        if not os.path.exists(os.path.join(base_folder, "configs")):
            base_folder = os.path.dirname(base_folder)
    else:
        base_folder = os.getcwd()
    osm_config_path = os.path.join(base_folder, "configs", REGIONS_CONFIG)
    with open(osm_config_path, "r") as f:
        osm_config = yaml.safe_load(f)
    if len(args) == 0:
        return osm_config
    elif len(args) == 1:
        return osm_config[args[0]]
    else:
        return tuple([osm_config[a] for a in args])


def configure_logging(snakemake, skip_handlers: bool = False) -> None:
    """
    Configure the basic behaviour for the logging module.

    Note: Must only be called once from the __main__ section of a script.

    The setup includes printing log messages to STDERR and to a log file defined
    by either (in priority order): snakemake.log.python, snakemake.log[0] or "logs/{rulename}.log".
    Additional keywords from logging.basicConfig are accepted via the snakemake configuration
    file under snakemake.config.logging.

    Parameters
    ----------
    snakemake : snakemake object
        Your snakemake object containing a snakemake.config and snakemake.log.
    skip_handlers : True | False (default)
        Do (not) skip the default handlers created for redirecting output to STDERR and file.
    """
    import logging

    kwargs = snakemake.config.get("logging", dict()).copy()
    kwargs.setdefault("level", "INFO")

    if skip_handlers is False:
        fallback_path = Path(__file__).parent.joinpath(
            "..", "logs", f"{snakemake.rule}.log"
        )
        logfile = snakemake.log.get(
            "python", snakemake.log[0] if snakemake.log else fallback_path
        )
        kwargs.update(
            {
                "handlers": [
                    # Prefer the "python" log, otherwise take the first log for each
                    # Snakemake rule
                    logging.FileHandler(logfile),
                    logging.StreamHandler(),
                ]
            }
        )
    logging.basicConfig(**kwargs, force=True)


def pdbcast(v: pd.Series, h: pd.Series) -> pd.DataFrame:
    """
    Broadcast two pandas Series into a DataFrame via an outer product.

    Parameters
    ----------
    v : pandas.Series
        Series providing the row index and the values broadcast down the rows.
    h : pandas.Series
        Series providing the column index and the values broadcast across columns.

    Returns
    -------
    pandas.DataFrame
        DataFrame indexed by ``v.index`` with columns ``h.index`` where entry
        ``(i, j)`` equals ``v[i] * h[j]``.
    """
    return pd.DataFrame(
        v.values.reshape((-1, 1)) * h.values, index=v.index, columns=h.index
    )


def update_p_nom_max(n: pypsa.Network) -> None:
    """
    Ensure ``p_nom_max`` is at least ``p_nom_min`` for all generators.

    When existing assets (e.g. from the OPSD project) are included, the already
    installed capacity may exceed the configured expansion limit. This sets
    ``n.generators.p_nom_max`` to the row-wise maximum of ``p_nom_min`` and
    ``p_nom_max`` so the optimisation stays feasible.

    Parameters
    ----------
    n : pypsa.Network
        Network whose ``generators.p_nom_max`` column is updated in place.
    """
    # if extendable carriers (solar/onwind/...) have capacity >= 0,
    # e.g. existing assets from the OPSD project are included to the network,
    # the installed capacity might exceed the expansion limit.
    # Hence, we update the assumptions.

    n.generators.p_nom_max = n.generators[["p_nom_min", "p_nom_max"]].max(1)


def aggregate_p_nom(n: pypsa.Network) -> pd.Series:
    """
    Aggregate optimal nominal power capacity per carrier.

    Parameters
    ----------
    n : pypsa.Network
        Solved network.

    Returns
    -------
    pandas.Series
        Optimal nominal power (``p_nom_opt``) of generators, storage units and
        links plus the mean load, grouped by carrier.
    """
    return pd.concat(
        [
            n.generators.groupby("carrier").p_nom_opt.sum(),
            n.storage_units.groupby("carrier").p_nom_opt.sum(),
            n.links.groupby("carrier").p_nom_opt.sum(),
            n.loads_t.p.groupby(n.loads.carrier, axis=1).sum().mean(),
        ]
    )


def aggregate_p(n: pypsa.Network) -> pd.Series:
    """
    Aggregate dispatched power per carrier.

    Parameters
    ----------
    n : pypsa.Network
        Solved network.

    Returns
    -------
    pandas.Series
        Total dispatched power of generators, storage units and stores, and the
        (negative) load, grouped by carrier.
    """
    return pd.concat(
        [
            n.generators_t.p.sum().groupby(n.generators.carrier).sum(),
            n.storage_units_t.p.sum().groupby(n.storage_units.carrier).sum(),
            n.stores_t.p.sum().groupby(n.stores.carrier).sum(),
            -n.loads_t.p.sum().groupby(n.loads.carrier).sum(),
        ]
    )


def aggregate_e_nom(n: pypsa.Network) -> pd.Series:
    """
    Aggregate optimal nominal energy storage capacity per carrier.

    Parameters
    ----------
    n : pypsa.Network
        Solved network.

    Returns
    -------
    pandas.Series
        Optimal energy capacity of storage units (``p_nom_opt * max_hours``) and
        stores (``e_nom_opt``), grouped by carrier.
    """
    return pd.concat(
        [
            (n.storage_units["p_nom_opt"] * n.storage_units["max_hours"])
            .groupby(n.storage_units["carrier"])
            .sum(),
            n.stores["e_nom_opt"].groupby(n.stores.carrier).sum(),
        ]
    )


def aggregate_p_curtailed(n: pypsa.Network) -> pd.Series:
    """
    Aggregate curtailed power per carrier.

    Parameters
    ----------
    n : pypsa.Network
        Solved network.

    Returns
    -------
    pandas.Series
        Curtailed power of generators (available minus dispatched) and storage
        units (inflow minus dispatch), grouped by carrier.
    """
    return pd.concat(
        [
            (
                (
                    n.generators_t.p_max_pu.sum().multiply(n.generators.p_nom_opt)
                    - n.generators_t.p.sum()
                )
                .groupby(n.generators.carrier)
                .sum()
            ),
            (
                (n.storage_units_t.inflow.sum() - n.storage_units_t.p.sum())
                .groupby(n.storage_units.carrier)
                .sum()
            ),
        ]
    )


def aggregate_costs(
    n: pypsa.Network,
    flatten: bool = False,
    opts: dict | None = None,
    existing_only: bool = False,
) -> pd.Series:
    """
    Aggregate capital and marginal system costs per component and carrier.

    Parameters
    ----------
    n : pypsa.Network
        Solved network.
    flatten : bool, default False
        If True, collapse the result into a single Series combining capital and
        marginal costs (marginal costs of conventional technologies are renamed
        with a `` marginal`` suffix). Requires ``opts``.
    opts : dict, optional
        Options dictionary; must contain ``"conv_techs"`` when ``flatten`` is True.
    existing_only : bool, default False
        If True, use installed capacities (``p_nom``/``e_nom``) instead of the
        optimised ones (``p_nom_opt``/``e_nom_opt``).

    Returns
    -------
    pandas.Series
        Costs indexed by (component, cost type, carrier), or a flattened Series
        when ``flatten`` is True.
    """
    components = dict(
        Link=("p_nom", "p0"),
        Generator=("p_nom", "p"),
        StorageUnit=("p_nom", "p"),
        Store=("e_nom", "p"),
        Line=("s_nom", None),
        Transformer=("s_nom", None),
    )

    costs = {}
    for c, (p_nom, p_attr) in zip(
        n.iterate_components(components.keys(), skip_empty=False), components.values()
    ):
        if c.df.empty:
            continue
        if not existing_only:
            p_nom += "_opt"
        costs[(c.list_name, "capital")] = (
            (c.df[p_nom] * c.df.capital_cost).groupby(c.df.carrier).sum()
        )
        if p_attr is not None:
            p = c.pnl[p_attr].sum()
            if c.name == "StorageUnit":
                p = p.loc[p > 0]
            costs[(c.list_name, "marginal")] = (
                (p * c.df.marginal_cost).groupby(c.df.carrier).sum()
            )
    costs = pd.concat(costs)

    if flatten:
        assert opts is not None
        conv_techs = opts["conv_techs"]

        costs = costs.reset_index(level=0, drop=True)
        costs = costs["capital"].add(
            costs["marginal"].rename({t: t + " marginal" for t in conv_techs}),
            fill_value=0.0,
        )

    return costs


def progress_retrieve(
    url: str,
    file: str,
    data=None,
    headers: dict | None = None,
    disable_progress: bool = False,
    roundto: float = 1.0,
) -> None:
    """
    Function to download data from a url with a progress bar progress in
    retrieving data.

    Parameters
    ----------
    url : str
        Url to download data from
    file : str
        File where to save the output
    data : dict
        Data for the request (default None), when not none Post method is used
    disable_progress : bool
        When true, no progress bar is shown
    roundto : float
        (default 0) Precision used to report the progress
        e.g. 0.1 stands for 88.1, 10 stands for 90, 80
    """
    import urllib

    from tqdm import tqdm

    pbar = tqdm(total=100, disable=disable_progress)

    def dlProgress(count, blockSize, totalSize, roundto=roundto):
        pbar.n = round(count * blockSize * 100 / totalSize / roundto) * roundto
        pbar.refresh()

    if data is not None:
        data = urllib.parse.urlencode(data).encode()

    if headers:
        req = urllib.request.Request(url, headers=headers)
        with urllib.request.urlopen(req) as response:
            with open(file, "wb") as f:
                f.write(response.read())

    else:
        urllib.request.urlretrieve(url, file, reporthook=dlProgress, data=data)


def content_retrieve(
    url: str,
    data: dict | None = None,
    headers: dict | None = None,
    max_retries: int = 3,
    backoff_factor: float = 0.3,
) -> io.BytesIO:
    """
    Retrieve the content of a url with improved robustness.

    This function uses a more robust approach to handle permission issues
    and avoid being blocked by the server. It implements exponential backoff
    for retries and rotates user agents.

    Parameters
    ----------
    url : str
        URL to retrieve the content from
    data : dict, optional
        Data for the request, by default None
    headers : dict, optional
        Headers for the request, defaults to a fake user agent
        If no headers are wanted at all, pass an empty dict.
    max_retries : int, optional
        Maximum number of retries, by default 3
    backoff_factor : float, optional
        Factor to apply between attempts, by default 0.3
    """
    if headers is None:
        ua = UserAgent()
        headers = {
            "User-Agent": ua.random,
            "Upgrade-Insecure-Requests": "1",
            "Accept": "text/html,application/xhtml+xml,application/xml;q=0.9,image/webp,*/*;q=0.8",
            "Accept-Language": "en-US,en;q=0.5",
            "Accept-Encoding": "gzip, deflate, br",
            "DNT": "1",
            "Connection": "keep-alive",
            "Referer": "https://www.google.com/",
        }

    session = requests.Session()

    for i in range(max_retries):
        try:
            response = session.get(url, headers=headers, data=data)
            response.raise_for_status()
            return io.BytesIO(response.content)
        except (
            requests.exceptions.RequestException,
            requests.exceptions.HTTPError,
        ) as e:
            if i == max_retries - 1:  # last attempt
                raise
            else:
                # Exponential backoff
                wait_time = backoff_factor * (2**i) + np.random.uniform(0, 0.1)
                time.sleep(wait_time)

                # Rotate user agent for next attempt
                headers["User-Agent"] = UserAgent().random

    raise Exception("Max retries exceeded")


def get_aggregation_strategies(aggregation_strategies: dict) -> tuple[dict, dict]:
    """
    Default aggregation strategies that cannot be defined in .yaml format must
    be specified within the function, otherwise (when defaults are passed in
    the function's definition) they get lost when custom values are specified
    in the config.
    """
    import numpy as np

    # to handle the new version of PyPSA.
    try:
        from pypsa.clustering.spatial import _make_consense
    except Exception:
        # TODO: remove after new release and update minimum pypsa version
        from pypsa.clustering.spatial import _make_consense

    bus_strategies = dict(country=_make_consense("Bus", "country"))
    bus_strategies.update(aggregation_strategies.get("buses", {}))

    generator_strategies = {"build_year": lambda x: 0, "lifetime": lambda x: np.inf}
    generator_strategies.update(aggregation_strategies.get("generators", {}))

    return bus_strategies, generator_strategies


def mock_snakemake(
    rulename: str,
    root_dir: str | Path | None = None,
    configfiles: str | list | None = None,
    submodule_dir: str | None = None,
    **wildcards,
):
    """
    This function is expected to be executed from the "scripts"-directory of "
    the snakemake project. It returns a snakemake.script.Snakemake object,
    based on the Snakefile.

    If a rule has wildcards, you have to specify them in **wildcards**.

    Parameters
    ----------
    rulename: str
        name of the rule for which the snakemake object should be generated
    root_dir: str/path-like
        path to the root directory of the snakemake project
    configfiles: list, str
        list of configfiles to be used to update the config
    submodule_dir: str, Path
        in case PyPSA-Earth is used as a submodule, submodule_dir is
        the path of pypsa-earth relative to the project directory.
    **wildcards:
        keyword arguments fixing the wildcards. Only necessary if wildcards are
        needed.
    """
    import os

    # Avoid silently treating the former ``configfile`` argument as a wildcard
    if "configfile" in wildcards:
        raise TypeError("mock_snakemake(): 'configfile' was renamed to 'configfiles'.")

    import snakemake as sm
    from packaging import version
    from pypsa.definitions.structures import Dict
    from snakemake import __version__ as sm_version
    from snakemake.api import Workflow
    from snakemake.common import SNAKEFILE_CHOICES
    from snakemake.logging import LoggerManager
    from snakemake.script import Snakemake
    from snakemake.settings.types import (
        ConfigSettings,
        DAGSettings,
        OutputSettings,
        ResourceSettings,
        StorageSettings,
        WorkflowSettings,
    )

    script_dir = Path(__file__).parent.resolve()
    if root_dir is None:
        root_dir = script_dir.parent
    else:
        root_dir = Path(root_dir).resolve()

    workdir = None
    user_in_script_dir = Path.cwd().resolve() == script_dir
    if str(submodule_dir) in __file__:
        # the submodule_dir path is only need to locate the project dir
        os.chdir(Path(__file__[: __file__.find(str(submodule_dir))]))
    elif user_in_script_dir:
        os.chdir(root_dir)
    elif Path.cwd().resolve() != root_dir:
        logger.info(
            "Not in scripts or root directory, will assume this is a separate workdir"
        )
        workdir = Path.cwd()

    try:
        for p in SNAKEFILE_CHOICES:
            p = root_dir / p
            if os.path.exists(p):
                snakefile = p
                break
        if configfiles is None:
            configfiles = []
        elif isinstance(configfiles, str):
            configfiles = [configfiles]

        resource_settings = ResourceSettings()
        config_settings = ConfigSettings(configfiles=map(Path, configfiles))
        workflow_settings = WorkflowSettings()
        storage_settings = StorageSettings()
        dag_settings = DAGSettings(rerun_triggers=[])

        workflow_kwargs = dict(
            config_settings=config_settings,
            resource_settings=resource_settings,
            workflow_settings=workflow_settings,
            storage_settings=storage_settings,
            dag_settings=dag_settings,
            storage_provider_settings=dict(),
            overwrite_workdir=workdir,
        )

        # Snakemake version-dependent logger handling. Pass Snakemake its own
        # logger: handing over this module's logger lets Snakemake attach its
        # formatter to it, which drops message arguments and tracebacks.
        if version.parse(sm_version) >= version.parse("9.14.6"):
            from snakemake.logging import logger as sm_logger

            output_settings = OutputSettings()
            workflow_kwargs["logger_manager"] = LoggerManager(
                logger=sm_logger, settings=output_settings
            )

        workflow = Workflow(**workflow_kwargs)
        workflow.include(snakefile)

        if configfiles:
            for f in configfiles:
                if not os.path.exists(f):
                    raise FileNotFoundError(f"Config file {f} does not exist.")
                workflow.configfile(f)

        workflow.global_resources = {}
        rule = workflow.get_rule(rulename)
        dag = sm.dag.DAG(workflow, rules=[rule])
        wc = Dict(wildcards)
        job = sm.jobs.Job(rule, dag, wc)

        def make_accessable(*ios):
            for io in ios:
                for i, _ in enumerate(io):
                    io[i] = os.path.abspath(io[i])

        make_accessable(job.input, job.output, job.log)
        snakemake = Snakemake(
            job.input,
            job.output,
            job.params,
            job.wildcards,
            job.threads,
            job.resources,
            job.log,
            job.dag.workflow.config,
            job.rule.name,
            None,
        )
        # Not set by the Snakemake constructor; used e.g. by make_statistics
        snakemake.benchmark = job.benchmark

        # create log and output dir if not existent
        for path in list(snakemake.log) + list(snakemake.output):
            Path(path).parent.mkdir(parents=True, exist_ok=True)

    finally:
        if user_in_script_dir:
            os.chdir(script_dir)
    return snakemake


def two_2_three_digits_country(two_code_country: str) -> str:
    """
    Convert 2-digit to 3-digit country code:

    Parameters
    ----------
    two_code_country: str
        2-digit country name

    Returns
    ----------
    three_code_country: str
        3-digit country name
    """
    if two_code_country == "SN-GM":
        return f"{two_2_three_digits_country('SN')}-{two_2_three_digits_country('GM')}"

    three_code_country = coco.convert(two_code_country, to="ISO3")
    return three_code_country


def three_2_two_digits_country(three_code_country: str) -> str:
    """
    Convert 3-digit to 2-digit country code:

    Parameters
    ----------
    three_code_country: str
        3-digit country name

    Returns
    ----------
    two_code_country: str
        2-digit country name
    """
    if three_code_country == "SEN-GMB":
        return f"{three_2_two_digits_country('SN')}-{three_2_two_digits_country('GM')}"

    two_code_country = coco.convert(three_code_country, to="ISO2")
    return two_code_country


def convert_country_codes(
    country_codes: pd.Series | list[str],
    src: str | None,
    to: str,
) -> pd.Series | list[str]:
    """
    Convert country codes for a Series or list.

    Parameters
    ----------
    country_codes: pandas.Series or list
        Country codes to convert.
    src: str or None, default None
        Source format. If None, country_converter auto-detects the source.
    to: str, default "ISO3"
        Target format.

    Returns
    ----------
    converted_country_codes: pandas.Series or list
        Converted country codes.
    """
    custom_codes = {
        ("SEN-GMB", "ISO2"): "SN-GM",
        ("SEN-GMB", "ISO3"): "SEN-GMB",
        ("SN-GM", "ISO2"): "SN-GM",
        ("SN-GM", "ISO3"): "SEN-GMB",
    }

    if isinstance(country_codes, (pd.Series, list)):
        unique_codes = set(country_codes)
    else:
        raise ValueError(
            "Input must be a pandas Series or list containing country codes."
        )

    # convert only the unique codes to avoid redundant conversions
    converted_codes = coco.convert(
        names=unique_codes,
        src=src,
        to=to,
    )

    # replace custom codes in the converted codes
    for (custom_code, target_format), custom_value in custom_codes.items():
        if target_format.lower() != to.lower():
            continue
        for id, cvalue in enumerate(unique_codes):
            if cvalue.lower() == custom_code.lower():
                converted_codes[id] = custom_codes[(custom_code, target_format)]

    replace_dict = dict(zip(unique_codes, converted_codes))

    # prepare output
    if isinstance(country_codes, pd.Series):
        converted_country_codes = country_codes.map(replace_dict)
    elif isinstance(country_codes, list):
        converted_country_codes = [replace_dict[code] for code in country_codes]

    return converted_country_codes


def three_2_two_digits_countries(
    three_code_countries: pd.Series | list[str],
) -> pd.Series | list[str]:
    """
    Convert 3-digit to 2-digit country codes for a Series or list.

    Parameters
    ----------
    three_code_countries: pandas.Series or list
        3-digit country names

    Returns
    ----------
    two_code_countries: pandas.Series or list
        2-digit country names
    """
    return convert_country_codes(three_code_countries, src=None, to="ISO2")


def two_digits_2_name_country(
    two_code_country: str, nocomma: bool = False, remove_start_words: list = []
) -> str:
    """
    Convert 2-digit country code to full name country:

    Parameters
    ----------
    two_code_country: str
        2-digit country name
    nocomma: bool (optional, default False)
        When true, country names with comma are extended to remove the comma.
        Example CD -> Congo, The Democratic Republic of -> The Democratic Republic of Congo
    remove_start_words: list (optional, default empty)
        When a sentence starts with any of the provided words, the beginning is removed.
        e.g. The Democratic Republic of Congo -> Democratic Republic of Congo (remove_start_words=["The"])

    Returns
    ----------
    full_name: str
        full country name
    """
    if two_code_country == "SN-GM":
        return f"{two_digits_2_name_country('SN')}-{two_digits_2_name_country('GM')}"

    full_name = coco.convert(two_code_country, to="name_short")

    if nocomma:
        # separate list by delim
        splits = full_name.split(", ")

        # reverse the order
        splits.reverse()

        # return the merged string
        full_name = " ".join(splits)

    # when list is non empty
    if remove_start_words:
        # loop over every provided word
        for word in remove_start_words:
            # when the full_name starts with the desired word, then remove it
            if full_name.startswith(word):
                full_name = full_name.replace(word, "", 1)

    return full_name


def country_name_2_two_digits(country_name: str) -> str:
    """
    Convert full country name to 2-digit country code.

    Parameters
    ----------
    country_name: str
        country name

    Returns
    ----------
    two_code_country: str
        2-digit country name
    """
    if (
        country_name
        == f"{two_digits_2_name_country('SN')}-{two_digits_2_name_country('GM')}"
    ):
        return "SN-GM"

    full_name = coco.convert(country_name, to="ISO2")
    return full_name


def read_csv_nafix(file: str | Path, **kwargs) -> pd.DataFrame:
    "Function to open a csv as pandas file and standardize the na value"
    if "keep_default_na" not in kwargs:
        kwargs["keep_default_na"] = False
    if "na_values" not in kwargs:
        kwargs["na_values"] = NA_VALUES

    if isinstance(file, str) and (
        file.startswith("http://") or file.startswith("https://")
    ):
        return pd.read_csv(file, **kwargs)

    if os.path.exists(file) and os.stat(file).st_size > 0:
        return pd.read_csv(file, **kwargs)
    else:
        return pd.DataFrame()


def to_csv_nafix(df: pd.DataFrame, path: str | Path | None, **kwargs):
    """
    Write a DataFrame to CSV using the project's standard NA representation.

    Counterpart to :func:`read_csv_nafix`. Empty DataFrames are written as an
    empty file so downstream Snakemake rules still find their expected output.

    Parameters
    ----------
    df : pandas.DataFrame
        DataFrame to write.
    path : str or pathlib.Path
        Destination file path.
    **kwargs
        Additional keyword arguments forwarded to
        :meth:`pandas.DataFrame.to_csv`; any ``na_rep`` is overridden with the
        project default.

    Returns
    -------
    str or None
        The CSV as a string if ``path`` is None and the frame is non-empty,
        otherwise None.
    """
    if "na_rep" in kwargs:
        del kwargs["na_rep"]
    # if len(df) > 0:
    if not df.empty or not df.columns.empty:
        return df.to_csv(path, **kwargs, na_rep=NA_VALUES[0])
    else:
        with open(path, "w") as fp:
            pass


def add_transform_iso3(
    df: pd.DataFrame,
    source: str = "Entity code",
    target: str = "name_short",
    output: str = "region_name",
) -> pd.DataFrame:
    """
    Transform a column containing ISO3 codes into another country-code or country-name
    format and store the result in a new column.

    Parameters
    ----------
    df : pd.DataFrame
        Input DataFrame.
    source : str
        Name of the column in ``df`` containing country names.
    target : str
        Target format as expected by ``coco.convert``,e.g. ``"name_short"`` or ``"ISO2"``.
    output : str
        Name of a new output column of ``df`` to keep converted region names.

    Returns
    -------
    df : pd.DataFrame
        DataFrame with an additional column containing the converted region names.

    """
    # coco.convert is pretty slow when being applied over the whole column directly
    cats = df[source].astype("category").cat.categories
    target_codes = coco.convert(names=cats.tolist(), to=target)

    if isinstance(target_codes, str):
        target_codes = [target_codes]

    country_name_mapping = dict(zip(cats, target_codes))
    df[output] = df[source].map(country_name_mapping)

    return df


def save_to_geojson(df: gpd.GeoDataFrame, fn: str | Path) -> None:
    """
    Save a (Geo)DataFrame to a GeoJSON file, overwriting any existing file.

    Empty frames are written as an empty file to avoid breaking Snakemake rules
    that expect the output to exist.

    Parameters
    ----------
    df : geopandas.GeoDataFrame
        (Geo)DataFrame to save.
    fn : str or pathlib.Path
        Destination file path.
    """
    if os.path.exists(fn):
        os.unlink(fn)  # remove file if it exists

    # save file if the (Geo)DataFrame is non-empty
    if df.empty:
        # create empty file to avoid issues with snakemake
        with open(fn, "w") as fp:
            pass
    else:
        # save file
        df.to_file(fn, driver="GeoJSON")


def read_geojson(
    fn: str | Path, cols: list = [], dtype: dict | None = None, crs: str = "EPSG:4326"
) -> gpd.GeoDataFrame:
    """
    Function to read a geojson file fn. When the file is empty, then an empty
    GeoDataFrame is returned having columns cols, the specified crs and the
    columns specified by the dtype dictionary it not none.

    Parameters:
    ------------
    fn : str
        Path to the file to read
    cols : list
        List of columns of the GeoDataFrame
    dtype : dict
        Dictionary of the type of the object by column
    crs : str
        CRS of the GeoDataFrame
    """
    # if the file is non-zero, read the geodataframe and return it
    if os.path.getsize(fn) > 0:
        return gpd.read_file(fn)
    else:
        # else return an empty GeoDataFrame
        df = gpd.GeoDataFrame(columns=cols, geometry=[], crs=crs)
        if isinstance(dtype, dict):
            for k, v in dtype.items():
                df[k] = df[k].astype(v)
        return df


def create_country_list(input: list[str], iso_coding: bool = True) -> list[str]:
    """
    Create a country list for defined regions..

    Parameters
    ----------
    input : str
        Any two-letter country name, regional name, or continent given in the regions config file.
        Country name duplications won't distort the result.
        Examples are:
        ["NG","ZA"], downloading osm data for Nigeria and South Africa
        ["africa"], downloading data for Africa
        ["NAR"], downloading data for the North African Power Pool
        ["TEST"], downloading data for a customized test set.
        ["NG","ZA","NG"], won't distort result.

    Returns
    -------
    full_codes_list : list
        Example ["NG","ZA"]
    """
    import logging

    _logger = logging.getLogger(__name__)
    _logger.setLevel(logging.INFO)

    def filter_codes(c_list, iso_coding=True):
        """
        Filter list according to the specified coding.

        When iso code are implemented (iso_coding=True), then remove the
        geofabrik-specific ones. When geofabrik codes are
        selected(iso_coding=False), ignore iso-specific names.
        """
        if (
            iso_coding
        ):  # if country lists are in iso coding, then check if they are 2-string
            # 2-code countries
            ret_list = [c for c in c_list if len(c) == 2]

            # check if elements have been removed and return a working if so
            if len(ret_list) < len(c_list):
                _logger.warning(
                    "Specified country list contains the following non-iso codes: "
                    + ", ".join(list(set(c_list) - set(ret_list)))
                )

            return ret_list
        else:
            return c_list  # [c for c in c_list if c not in iso_to_geofk_dict]

    full_codes_list = []

    world_iso, continent_regions = read_osm_config("world_iso", "continent_regions")

    for value1 in input:
        codes_list = []
        # extract countries in world
        if value1 == "Earth":
            for continent in world_iso.keys():
                codes_list.extend(list(world_iso[continent]))

        # extract countries in continent
        elif value1 in world_iso.keys():
            codes_list = list(world_iso[value1])

        # extract countries in regions
        elif value1 in continent_regions.keys():
            codes_list = continent_regions[value1]

        # extract countries
        else:
            codes_list.extend([value1])

        # create a list with all countries
        full_codes_list.extend(codes_list)

    # Sorting gives a canonical order to keep Snakemake params stable across runs,
    # allowing CI to reuse cached rules. dict.fromkeys() is used instead of set()
    # to deduplicate while preserving insertion order (set() ordering is non-deterministic).
    full_codes_list = sorted(
        filter_codes(list(dict.fromkeys(full_codes_list)), iso_coding=iso_coding)
    )

    return full_codes_list


def get_last_commit_message(path: str | Path) -> str | None:
    """
    Function to get the last PyPSA-Earth Git commit message.

    Returns
    -------
    result : string
    """
    _logger = logging.getLogger(__name__)
    last_commit_message = None
    backup_cwd = os.getcwd()
    try:
        os.chdir(path)
        last_commit_message = (
            subprocess.check_output(
                ["git", "log", "-n", "1", "--pretty=format:%H %s"],
                stderr=subprocess.STDOUT,
            )
            .decode()
            .strip()
        )
    except subprocess.CalledProcessError as e:
        _logger.warning(f"Error executing Git: {e}")

    os.chdir(backup_cwd)
    return last_commit_message


def update_config_dictionary(
    config_dict: dict,
    parameter_key_to_fill: str = "lines",
    dict_to_use: dict = {"geometry": "first", "bounds": "first"},
) -> dict:
    """
    Ensure a configuration sub-dictionary exists and update it with defaults.

    Parameters
    ----------
    config_dict : dict
        Configuration dictionary to update in place.
    parameter_key_to_fill : str, default "lines"
        Key under which the sub-dictionary is created if absent.
    dict_to_use : dict, default {"geometry": "first", "bounds": "first"}
        Key/value pairs merged into ``config_dict[parameter_key_to_fill]``.

    Returns
    -------
    dict
        The updated configuration dictionary.
    """
    config_dict.setdefault(parameter_key_to_fill, {})
    config_dict[parameter_key_to_fill].update(dict_to_use)
    return config_dict


def create_network_topology(
    n: pypsa.Network,
    prefix: str,
    like: str = "ac",
    connector: str = " <-> ",
    bidirectional: bool = True,
) -> pd.DataFrame:
    """
    Create a network topology like the power transmission network.

    Parameters
    ----------
    n : pypsa.Network
    prefix : str
    connector : str
    bidirectional : bool, default True
        True: one link for each connection
        False: one link for each connection and direction (back and forth)

    Returns
    -------
    pd.DataFrame with columns bus0, bus1 and length
    """

    ln_attrs = ["bus0", "bus1", "length"]
    lk_attrs = ["bus0", "bus1", "length", "underwater_fraction"]

    # TODO: temporary fix for when underwater_fraction is not found
    if "underwater_fraction" not in n.links.columns:
        if n.links.empty:
            n.links["underwater_fraction"] = None
        else:
            n.links["underwater_fraction"] = 0.0

    candidates = pd.concat(
        [n.lines[ln_attrs], n.links.loc[n.links.carrier == "DC", lk_attrs]]
    ).fillna(0)

    positive_order = candidates.bus0 < candidates.bus1
    candidates_p = candidates[positive_order]
    swap_buses = {"bus0": "bus1", "bus1": "bus0"}
    candidates_n = candidates[~positive_order].rename(columns=swap_buses)
    candidates = pd.concat([candidates_p, candidates_n])

    def make_index(c):
        return prefix + c.bus0 + connector + c.bus1

    topo = candidates.groupby(["bus0", "bus1"], as_index=False).mean()
    topo.index = topo.apply(make_index, axis=1)

    if not bidirectional:
        topo_reverse = topo.copy()
        topo_reverse.rename(columns=swap_buses, inplace=True)
        topo_reverse.index = topo_reverse.apply(make_index, axis=1)
        topo = pd.concat([topo, topo_reverse])

    return topo


def create_dummy_data(n: pypsa.Network, sector: str, carriers: list) -> pd.DataFrame:
    """
    Create randomised dummy demand data for a sector (placeholder/testing use).

    Parameters
    ----------
    n : pypsa.Network
        Network providing the AC bus index used as the data index.
    sector : str
        Sector to create dummy data for. Only ``"industry"`` is supported.
    carriers : list
        Unused; kept for interface compatibility.

    Returns
    -------
    pandas.DataFrame
        Random integer demand values indexed by AC bus with one column per
        industry carrier.

    Raises
    ------
    Exception
        If ``sector`` is not ``"industry"``.
    """
    ind = n.buses_t.p.index
    ind = n.buses.index[n.buses.carrier == "AC"]

    if sector == "industry":
        col = [
            "electricity",
            "coal",
            "coke",
            "solid biomass",
            "methane",
            "hydrogen",
            "low-temperature heat",
            "naphtha",
            "process emission",
            "process emission from feedstock",
            "current electricity",
        ]
    else:
        raise Exception("sector not found")
    data = (
        np.random.randint(10, 500, size=(len(ind), len(col))) * 1000 * 1
    )  # TODO change 1 with temp. resolution

    return pd.DataFrame(data, index=ind, columns=col)


def cycling_shift(
    df: pd.DataFrame | pd.Series, steps: int = 1
) -> pd.DataFrame | pd.Series:
    """
    Cyclic shift on index of pd.Series|pd.DataFrame by number of steps.
    """
    df = df.copy()
    new_index = np.roll(df.index, steps)
    df.values[:] = df.reindex(index=new_index).values
    return df


def get_country(target: str, **keys: str) -> str | float:
    """
    Function to convert country codes using pycountry.

    Parameters
    ----------
    target: str
        Desired type of country code.
        Examples:
        - 'alpha_3' for 3-digit
        - 'alpha_2' for 2-digit
        - 'name' for full country name
    keys: dict
        Specification of the country name and reference system.
        Examples:
        - alpha_3="ZAF" for 3-digit
        - alpha_2="ZA" for 2-digit
        - name="South Africa" for full country name

    Returns
    -------
    country code as requested in keys or np.nan, when country code is not recognized

    Example of usage
    -------
    - Convert 2-digit code to 3-digit codes: get_country('alpha_3', alpha_2="ZA")
    - Convert 3-digit code to 2-digit codes: get_country('alpha_2', alpha_3="ZAF")
    - Convert 2-digit code to full name: get_country('name', alpha_2="ZA")
    """
    import pycountry as pyc

    assert len(keys) == 1
    try:
        return getattr(pyc.countries.get(**keys), target)
    except (KeyError, AttributeError):
        return np.nan


def download_GADM(
    country_code: str, update: bool = False, out_logging: bool = False
) -> tuple[str, str]:
    """
    Download gpkg file from GADM for a given country code.

    Parameters
    ----------
    country_code : str
        Two letter country codes of the downloaded files
    update : bool
        Update = true, forces re-download of files

    Returns
    -------
    gpkg file per country
    """

    GADM_filename = f"gadm36_{two_2_three_digits_country(country_code)}"
    GADM_url = f"https://biogeo.ucdavis.edu/data/gadm3.6/gpkg/{GADM_filename}_gpkg.zip"
    _logger = logging.getLogger(__name__)
    GADM_inputfile_zip = os.path.join(
        os.getcwd(),
        "data",
        "raw",
        "gadm",
        GADM_filename,
        GADM_filename + ".zip",
    )  # Input filepath zip

    GADM_inputfile_gpkg = os.path.join(
        os.getcwd(),
        "data",
        "raw",
        "gadm",
        GADM_filename,
        GADM_filename + ".gpkg",
    )  # Input filepath gpkg

    if not os.path.exists(GADM_inputfile_gpkg) or update is True:
        if out_logging:
            _logger.warning(
                f"Stage 4/4: {GADM_filename} of country {two_digits_2_name_country(country_code)} does not exist, downloading to {GADM_inputfile_zip}"
            )
        #  create data/osm directory
        os.makedirs(os.path.dirname(GADM_inputfile_zip), exist_ok=True)

        with requests.get(GADM_url, stream=True) as r:
            with open(GADM_inputfile_zip, "wb") as f:
                shutil.copyfileobj(r.raw, f)

        with zipfile.ZipFile(GADM_inputfile_zip, "r") as zip_ref:
            zip_ref.extractall(os.path.dirname(GADM_inputfile_zip))

    return GADM_inputfile_gpkg, GADM_filename


def _get_shape_col_gdf(
    path_to_gadm: str | None, co: str, gadm_layer_id: int, gadm_clustering: bool
) -> tuple[gpd.GeoDataFrame, str]:
    """
    Parameters
    ----------
    country_list : str
        List of the countries
    layer_id : int
        Layer to consider in the format GID_{layer_id}.
        When the requested layer_id is greater than the last available layer, then the last layer is selected.
        When a negative value is requested, then, the last layer is requested
    """
    from build_shapes import get_GADM_layer

    col = "name"
    if not gadm_clustering:
        gdf_shapes = gpd.read_file(path_to_gadm)
    else:
        if path_to_gadm:
            gdf_shapes = gpd.read_file(path_to_gadm)
            if "GADM_ID" in gdf_shapes.columns:
                col = "GADM_ID"

                if gdf_shapes[col][0][
                    :3
                ].isalpha():  # TODO clean later by changing all codes to 2 letters
                    gdf_shapes[col] = gdf_shapes[col].apply(
                        lambda name: three_2_two_digits_country(name[:3]) + name[3:]
                    )
            elif gdf_shapes[col][0][:2].isalpha() and gdf_shapes[col][0][:3].isalpha():
                gdf_shapes[col] = gdf_shapes[col].apply(
                    lambda name: three_2_two_digits_country(name[:3]) + name[3:]
                )
            else:
                gdf_shapes = get_GADM_layer([co], gadm_layer_id)
                col = "GID_{}".format(gadm_layer_id)
                gdf_shapes[col] = gdf_shapes[col].apply(
                    lambda name: three_2_two_digits_country(name[:3]) + name[3:]
                )
    gdf_shapes = gdf_shapes[gdf_shapes[col].str.contains(co)]
    return gdf_shapes, col


def locate_bus(
    df: pd.DataFrame,
    countries: list,
    gadm_level: int,
    path_to_gadm: str | None = None,
    gadm_clustering: bool = False,
    dropnull: bool = True,
    col_out: str | None = None,
) -> pd.DataFrame:
    """
    Function to locate the points of the dataframe df into the GADM shapefile.

    Parameters
    ----------
    df: pd.Dataframe
        Dataframe with mandatory x, y and country columns
    countries: list
        List of target countries
    gadm_level: int
        GADM level to be used
    path_to_gadm: str (default None)
        Path to the GADM shapefile
    gadm_clustering: bool (default False)
        True if gadm clustering is adopted
    dropnull: bool (default True)
        True if the rows with null values should be dropped
    col_out: str (default gadm_{gadm_level})
        Name of the output column
    """
    if col_out is None:
        col_out = "gadm_{}".format(gadm_level)
    df = df[df.country.isin(countries)]
    df[col_out] = None
    for co in countries:
        gdf_shape, col = _get_shape_col_gdf(
            path_to_gadm, co, gadm_level, gadm_clustering
        )
        sub_df = df.loc[df.country == co, ["x", "y", "country"]]
        gdf = gpd.GeoDataFrame(
            sub_df,
            geometry=gpd.points_from_xy(sub_df.x, sub_df.y),
            crs="EPSG:4326",
        )

        gdf_merged = gpd.sjoin_nearest(gdf, gdf_shape, how="inner", rsuffix="right")

        df.loc[gdf_merged.index, col_out] = gdf_merged[col]

    if dropnull:
        df = df[df[col_out].notnull()]

    return df


def get_conv_factors(sector: str) -> dict:
    """
    Return conversion factors from mass/volume units to TWh per fuel.

    The factors convert ktons (or m³) to TWh, based on the UN energy balance
    methodology (https://unstats.un.org/unsd/energy/balance/2014/05.pdf).

    Parameters
    ----------
    sector : str
        Sector to return factors for. Only ``"industry"`` is populated.

    Returns
    -------
    dict
        Mapping of fuel name to its conversion factor to TWh.
    """
    # Create a dictionary with all the conversion factors from ktons or m3 to TWh based on https://unstats.un.org/unsd/energy/balance/2014/05.pdf
    if sector == "industry":
        fuels_conv_toTWh = {
            "Gas Oil/ Diesel Oil": 0.01194,
            "Motor Gasoline": 0.01230,
            "Kerosene-type Jet Fuel": 0.01225,
            "Aviation gasoline": 0.01230,
            "Biodiesel": 0.01022,
            "Natural gas liquids": 0.01228,
            "Biogasoline": 0.007444,
            "Bitumen": 0.01117,
            "Fuel oil": 0.01122,
            "Liquefied petroleum gas (LPG)": 0.01313,
            "Liquified Petroleum Gas (LPG)": 0.01313,
            "Lubricants": 0.01117,
            "Naphtha": 0.01236,
            "Fuelwood": 0.00254,
            "Charcoal": 0.00819,
            "Patent fuel": 0.00575,
            "Brown coal briquettes": 0.00575,
            "Hard coal": 0.007167,
            "Hrad coal": 0.007167,
            "Other bituminous coal": 0.005556,
            "Anthracite": 0.005,
            "Peat": 0.00271,
            "Peat products": 0.00271,
            "Lignite": 0.003889,
            "Brown coal": 0.003889,
            "Sub-bituminous coal": 0.005555,
            "Coke-oven coke": 0.0078334,
            "Coke oven coke": 0.0078334,
            "Coke Oven Coke": 0.0078334,
            "Gasoline-type jet fuel": 0.01230,
            "Conventional crude oil": 0.01175,
            "Brown Coal Briquettes": 0.00575,
            "Refinery Gas": 0.01375,
            "Petroleum coke": 0.009028,
            "Coking coal": 0.007833,
            "Peat Products": 0.00271,
            "Petroleum Coke": 0.009028,
            "Additives and Oxygenates": 0.008333,
            "Bagasse": 0.002144,
            "Bio jet kerosene": 0.011111,
            "Crude petroleum": 0.011750,
            "Gas coke": 0.007326,
            "Gas Coke": 0.007326,
            "Refinery gas": 0.01375,
            "Coal Tar": 0.007778,
            "Paraffin waxes": 0.01117,
            "Ethane": 0.01289,
            "Oil shale": 0.00247,
            "Other kerosene": 0.01216,
            "ammonia": 0.00517,  # MWh (LHV) per tonne NH3 = 0.00517 TWh/kton
        }
    return fuels_conv_toTWh


def aggregate_fuels(sector: str) -> tuple[list[str], ...]:
    """
    Return the fuel names grouped by energy carrier category.

    Parameters
    ----------
    sector : str
        Sector for which to return the groupings (currently the same lists are
        returned regardless of the value).

    Returns
    -------
    tuple of list of str
        Six lists in the order ``(gas_fuels, oil_fuels, biomass_fuels,
        coal_fuels, heat, electricity)``.
    """
    gas_fuels = [
        "Natural gas (including LNG)",  #
        "Natural Gas (including LNG)",  #
    ]

    oil_fuels = [
        "Motor Gasoline",  ##
        "Liquefied petroleum gas (LPG)",  ##
        "Liquified Petroleum Gas (LPG)",  ##
        "Fuel oil",  ##
        "Kerosene-type Jet Fuel",  ##
        "Conventional crude oil",  #
        "Crude petroleum",  ##
        "Lubricants",
        "Naphtha",  ##
        "Gas Oil/ Diesel Oil",  ##
        "Petroleum coke",  ##
        "Petroleum Coke",  ##
        "Ethane",  ##
        "Bitumen",  ##
        "Refinery gas",  ##
        "Additives and Oxygenates",  #
        "Refinery Gas",  ##
        "Aviation gasoline",  ##
        "Gasoline-type jet fuel",  ##
        "Paraffin waxes",  ##
        "Natural gas liquids",  #
        "Other kerosene",
    ]

    biomass_fuels = [
        "Bagasse",  #
        "Fuelwood",  #
        "Biogases",
        "Biogasoline",  #
        "Biodiesel",  #
        "Charcoal",  #
        "Black Liquor",  #
        "Bio jet kerosene",  #
        "Animal waste",  #
        "Industrial Waste",  #
        "Industrial waste",
        "Municipal Wastes",  #
        "Vegetal waste",
    ]

    coal_fuels = [
        "Anthracite",
        "Brown coal",  #
        "Brown coal briquettes",  #
        "Coke oven coke",
        "Coke-oven coke",
        "Coke Oven Coke",
        "Coking coal",
        "Hard coal",  #
        "Hrad coal",  #
        "Other bituminous coal",
        "Sub-bituminous coal",
        "Coking coal",
        "Coke Oven Gas",  ##
        "Gas Coke",
        "Gasworks Gas",  ##
        "Lignite",  #
        "Peat",  #
        "Peat products",
        "Coal Tar",  ##
        "Brown Coal Briquettes",  ##
        "Gas coke",
        "Peat Products",
        "Oil shale",  #
        "Oil Shale",  #
        "Coal coke",  ##
        "Patent fuel",  ##
        "Blast Furnace Gas",  ##
        "Recovered gases",  ##
    ]

    electricity = ["Electricity"]

    heat = ["Heat", "Direct use of geothermal heat", "Direct use of solar thermal heat"]

    return gas_fuels, oil_fuels, biomass_fuels, coal_fuels, heat, electricity


def safe_divide(
    numerator: pd.DataFrame, denominator: float, default_value: float = np.nan
) -> pd.DataFrame:
    """
    Safe division function that returns NaN when the denominator is zero.
    """
    if denominator != 0.0:
        return numerator / denominator
    else:
        logging.warning(
            f"Division by zero: {numerator} / {denominator}, returning NaN."
        )
        return pd.DataFrame(np.nan, index=numerator.index, columns=numerator.columns)


def lossy_bidirectional_links(n: pypsa.Network, carrier: str) -> None:
    """
    Split bidirectional links of type carrier into two unidirectional links to include transmission losses.
    """

    # identify all links of type carrier
    carrier_i = n.links.query("carrier == @carrier").index

    if carrier_i.empty:
        return

    logger.info(f"Splitting bidirectional links with the carrier {carrier}")

    # set original links to be unidirectional
    n.links.loc[carrier_i, "p_min_pu"] = 0

    # add a new links that mirror the original links, but represent the reversed flow direction
    # the new links have a cost and length of 0 to not distort the overall cost and network length
    rev_links = (
        n.links.loc[carrier_i].copy().rename({"bus0": "bus1", "bus1": "bus0"}, axis=1)
    )
    rev_links["length_original"] = rev_links[
        "length"
    ]  # tracker for the length of the original links length
    rev_links["capital_cost"] = 0
    rev_links["length"] = 0
    rev_links["reversed"] = True  # tracker for easy identification of reversed links
    rev_links.index = rev_links.index.map(lambda x: x + "-reversed")

    # add the new reversed links to the network and fill the newly created trackers with default values for the other links
    n.links = pd.concat([n.links, rev_links], sort=False)
    n.links["reversed"] = n.links["reversed"].fillna(False).infer_objects(copy=False)
    n.links["length_original"] = n.links["length_original"].fillna(n.links.length)


def set_length_based_efficiency(
    n: pypsa.Network, carrier: str, bus_suffix: str, transmission_efficiency: dict
) -> None:
    """
    Set the efficiency of all links of type carrier in network n based on their length and the values specified in the config.
    Additionally add the length based electricity demand required for compression (if applicable).
    The bus_suffix refers to the suffix that differentiates the links bus0 from the corresponding electricity bus, i.e. " H2".
    Important:
    Call this function AFTER lossy_bidirectional_links when creating links that are both bidirectional and lossy,
    and have a length based electricity demand for compression. Otherwise the compression will not consistently take place at
    the inflow bus and instead vary between the inflow and the outflow bus.
    """

    # get the links length based efficiency and required compression
    if carrier not in transmission_efficiency:
        raise KeyError(
            f"An error occurred when setting the length based efficiency for the Links of type {carrier}."
            f"The Link type {carrier} was not found in the config under config['sector']['transmission_efficiency']."
        )
    efficiencies = transmission_efficiency[carrier]
    efficiency_static = efficiencies.get("efficiency_static", 1)
    efficiency_per_1000km = efficiencies.get("efficiency_per_1000km", 1)
    compression_per_1000km = efficiencies.get("compression_per_1000km", 0)

    # indetify all links of type carrier
    carrier_i = n.links.loc[n.links.carrier == carrier].index

    # identify the lengths of all links of type carrier
    # use "length_original" for lossy bidirectional links and "length" for any other link
    if ("reversed" in n.links.columns) and any(n.links.loc[carrier_i, "reversed"]):
        lengths = n.links.loc[carrier_i, "length_original"]
    else:
        lengths = n.links.loc[carrier_i, "length"]

    # set the links' length based efficiency
    n.links.loc[carrier_i, "efficiency"] = (
        efficiency_static * efficiency_per_1000km ** (lengths / 1e3)
    )

    # set the links's electricity demand for compression
    if compression_per_1000km > 0:
        # connect the links to their corresponding electricity buses
        n.links.loc[carrier_i, "bus2"] = n.links.loc[
            carrier_i, "bus0"
        ].str.removesuffix(bus_suffix)
        # TODO: use these lines to set bus 2 instead, once n.buses.location is functional and remove bus_suffix.
        """
        n.links.loc[carrier_i, "bus2"] = n.links.loc[carrier_i, "bus0"].map(
            n.buses.location
        )  # electricity
        """
        # set the required compression demand
        n.links.loc[carrier_i, "efficiency2"] = -compression_per_1000km * lengths / 1e3


def nearest_shape(
    n: pypsa.Network, path_shapes: str, crs: dict, tolerance: int = 100
) -> pypsa.Network:
    """
    Reassigns buses in the network `n` to the nearest country shape based on coordinates.

    Parameters
    ----------
    n: pypsa network
    path_shapes: str
        path to shapefile with geometries and 'name' column
    crs: str
        dict with keys 'geo_crs' and 'distance_crs' (e.g., EPSG codes or proj strings)
    tolerance: int, optional
        distance (in km) for assigning a shape to a bus (The default tolerance is 100 km)

    Returns
    -------
    pypsa network with modified 'country' column in n.buses

    """

    from pyproj import Transformer
    from shapely.geometry import Point

    # Load and reproject country shapes
    shapes = gpd.read_file(path_shapes).set_index("name")["geometry"]
    shapes = shapes.to_crs(crs["distance_crs"])

    # Create transformer once (from geo_crs to distance_crs)
    transformer = Transformer.from_crs(
        crs["geo_crs"], crs["distance_crs"], always_xy=True
    )

    for i in n.buses.index:
        # Original coordinates
        x, y = n.buses.loc[i, "x"], n.buses.loc[i, "y"]

        # Transform point directly
        x_proj, y_proj = transformer.transform(x, y)
        point_proj = Point(x_proj, y_proj)

        # Check containment
        contains = shapes.contains(point_proj)
        if contains.any():
            n.buses.loc[i, "country"] = contains[contains].index[0]
        else:
            distances = shapes.distance(point_proj).sort_values()
            if distances.iloc[0] < tolerance * 1e3:
                n.buses.loc[i, "country"] = distances.index[0]
            else:
                logger.warning(
                    f"The bus {i} is {distances.iloc[0]:.2f} meters away from {distances.index[0]} — unassigned."
                )

    return n


def branch(condition: bool, then, otherwise=None):
    """
    This is a placeholder function that exists in Snakemake versions > 8.3.0.
    It can be removed once Snakemake is updated to a compatible version.
    """
    if condition:
        return then

    if otherwise is None:
        if isinstance(then, dict):
            return {}
        elif isinstance(then, str):
            return []
        else:
            return None

    return otherwise


def rename_techs(label: str) -> str:
    """
    Normalise a technology label to a canonical, human-readable name.

    Removes location prefixes (e.g. ``"residential "``), collapses labels that
    contain a known keyword (e.g. ``"CHP"``) and applies explicit renamings
    (e.g. ``"onwind"`` to ``"onshore wind"``).

    Parameters
    ----------
    label : str
        Original technology label.

    Returns
    -------
    str
        Renamed technology label.
    """
    prefix_to_remove = [
        "residential ",
        "services ",
        "urban ",
        "rural ",
        "central ",
        "decentral ",
    ]

    rename_if_contains = [
        "CHP",
        "gas boiler",
        "biogas",
        "solar thermal",
        "air heat pump",
        "ground heat pump",
        "resistive heater",
        "Fischer-Tropsch",
    ]

    rename_if_contains_dict = {
        "water tanks": "hot water storage",
        "retrofitting": "building retrofitting",
        "H2": "H2",
        "battery": "battery storage",
        "CCS": "CCS",
    }

    rename = {
        "solar": "solar PV",
        "Sabatier": "methanation",
        "offwind": "offshore wind",
        "offwind-ac": "offshore wind (AC)",
        "offwind-dc": "offshore wind (DC)",
        "onwind": "onshore wind",
        "run_of_river": "hydroelectricity",
        "reservoir": "hydroelectricity",
        "PHS": "hydroelectricity",
        "co2 Store": "DAC",
        "co2 stored": "CO2 sequestration",
        "AC": "transmission lines",
        "DC": "transmission lines",
        "B2B": "transmission lines",
    }

    for ptr in prefix_to_remove:
        if label[: len(ptr)] == ptr:
            label = label[len(ptr) :]

    for rif in rename_if_contains:
        if rif in label:
            label = rif

    for old, new in rename_if_contains_dict.items():
        if old in label:
            label = new

    for old, new in rename.items():
        if old == label:
            label = new
    return label


def add_missing_carriers(n: pypsa.Network, carriers: Iterable) -> None:
    """
    Function to add missing carriers to the network without raising errors.
    """
    valid_carriers = {c for c in carriers if isinstance(c, str) and c.strip() != ""}
    missing_carriers = valid_carriers - set(n.carriers.index)
    if len(missing_carriers) > 0:
        for carrier in missing_carriers:
            n.add("Carrier", carrier)


def _is_year_tagged(carrier: str) -> bool:
    """Return True if carrier ends with a 4-digit year suffix (e.g. 'solar-2020')."""
    parts = carrier.rsplit("-", 1)
    return len(parts) == 2 and parts[1].isdigit() and len(parts[1]) == 4


def get_base_carrier(carrier: str) -> str:
    """
    Extract base carrier from carrier_gy format.

    Examples:
        "solar-2020" -> "solar"
        "offwind-ac-2020" -> "offwind-ac"
        "offwind-dc" -> "offwind-dc"
        "CCGT-2000" -> "CCGT"
    """
    if _is_year_tagged(carrier):
        return carrier.rsplit("-", 1)[0]
    return carrier


def get_aggregate_carriers(
    network: pypsa.Network,
    exclude_carriers: Iterable[str],
) -> set[str]:
    """
    Return carrier variants that should be aggregated.

    Exclusions are matched against the base carrier so that, for example,
    excluding ``coal`` also excludes internally year-tagged carriers such as
    ``coal-2020``.
    """
    excluded_carriers = set(exclude_carriers)
    return {
        carrier
        for carrier in network.generators.carrier.unique()
        if get_base_carrier(carrier) not in excluded_carriers
    }


def restore_base_carrier_names(n: pypsa.Network) -> None:
    """
    Restore carrier names from carrier_gy format (e.g., "solar-2020") to base carrier (e.g., "solar").

    This is called after all aggregation operations to clean up carrier names while
    preserving build year information in component names/indices.

    Generator indices keep build year information (e.g., "US0 1 solar-2025"), but carrier becomes base ("solar").

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network to modify in-place.
    """
    # Restore base carrier names for generators
    n.generators["carrier"] = n.generators["carrier"].apply(get_base_carrier)

    # Restore base carrier names for storage units
    n.storage_units["carrier"] = n.storage_units["carrier"].apply(get_base_carrier)

    logger.info("Restored base carrier names")


def add_year_suffix_to_carriers(n: pypsa.Network) -> None:
    """
    Extract year suffix from component names and append to carrier names.

    This is necessary for clustering to distinguish between generators/storage
    of the same technology but different vintage years.

    Parameters
    ----------
    n : pypsa.Network
        Original network to modify carrier names in-place.

    Returns
    -------
    None

    Examples
    --------
    Component name: "NG0 0 coal-1990"
    Original carrier: "coal"
    Modified carrier: "coal-1990"
    """
    for component in ["Generator", "StorageUnit"]:
        df = n.df(component)

        if df.empty or "carrier" not in df.columns:
            continue

        # Extract year suffix from index using regex
        # Pattern matches: base_name-YYYY at the end of the string
        pattern = r"-(\d{4})$"

        year_suffix = df.index.str.extract(pattern, expand=False)

        # Only modify carriers where year suffix was found
        has_year = year_suffix.notna()

        if has_year.any():
            df.loc[has_year, "carrier"] = (
                df.loc[has_year, "carrier"] + "-" + year_suffix[has_year]
            )

    # Add year suffixes to carriers for proper clustering of different vintage years
    logger.info("Added year suffixes to carrier names for clustering")


def sanitize_carriers(n: pypsa.Network, config: dict) -> None:
    """
    Sanitize the carrier information in a PyPSA Network object.

    The function ensures that all unique carrier names are present in the network's
    carriers attribute, and adds nice names and colors for each carrier according
    to the provided configuration dictionary.

    Parameters
    ----------
    n : pypsa.Network
        A PyPSA Network object that represents an electrical power system.
    config : dict
        A dictionary containing configuration information, specifically the
        "plotting" key with "nice_names" and "tech_colors" keys for carriers.

    Returns
    -------
    None
        The function modifies the 'n' PyPSA Network object in-place, updating the
        carriers attribute with nice names and colors.

    Warnings
    --------
    Raises a warning if any carrier's "tech_colors" are not defined in the config dictionary.
    """

    for c in n.iterate_components():
        if "carrier" in c.df:
            add_missing_carriers(n, c.df.carrier)

    carrier_i = n.carriers.index
    nice_names = (
        pd.Series(config["plotting"]["nice_names"])
        .reindex(carrier_i)
        .fillna(carrier_i.to_series())
    )

    n.carriers["nice_name"] = n.carriers.nice_name.where(
        n.carriers.nice_name != "", nice_names
    )

    tech_colors = config["plotting"]["tech_colors"]
    colors = pd.Series(tech_colors).reindex(carrier_i)

    # Try to fill missing colors with tech_colors after renaming
    missing_colors_i = colors[colors.isna()].index
    colors[missing_colors_i] = missing_colors_i.map(rename_techs).map(tech_colors)

    if colors.isna().any():
        missing_i = list(colors.index[colors.isna()])
        logger.warning(f"tech_colors for carriers {missing_i} not defined in config.")
    n.carriers["color"] = n.carriers.color.where(n.carriers.color != "", colors)


def sanitize_locations(n: pypsa.Network) -> None:
    """
    Fill missing bus coordinates and country codes from the ``location`` mapping.

    For buses that carry a ``location`` column, zero ``x``/``y`` coordinates and
    empty or missing ``country`` entries are replaced with the corresponding
    values of the referenced location bus.

    Parameters
    ----------
    n : pypsa.Network
        Network whose ``buses`` table is updated in place.
    """
    if "location" in n.buses.columns:
        n.buses["x"] = n.buses.x.where(n.buses.x != 0, n.buses.location.map(n.buses.x))
        n.buses["y"] = n.buses.y.where(n.buses.y != 0, n.buses.location.map(n.buses.y))
        n.buses["country"] = n.buses.country.where(
            n.buses.country.ne("") & n.buses.country.notnull(),
            n.buses.location.map(n.buses.country),
        )


def get_linetype_by_voltage_and_country(
    v_nom,
    country,
    linetypes,
    use_country_specific_types,
):
    """Return the closest line type from the selected mapping."""
    if "default" not in linetypes:
        raise ValueError("Missing 'default' line type mapping.")

    mapping_name = (
        country if use_country_specific_types and (country in linetypes) else "default"
    )

    mapping = linetypes[mapping_name]

    if not mapping:
        raise ValueError(
            f"Empty line type mapping found for line mapping '{mapping_name}'."
        )

    voltage = min(
        mapping,
        key=lambda candidate: abs(float(candidate) - float(v_nom)),
    )
    return mapping[voltage]


def cutout_overwrite_guard(cutout_dir: str, tutorial: bool) -> Callable:
    """
    Return a Snakemake input function that protects existing cutouts.

    The returned function checks whether the requested cutout file already
    exists. If it does, execution is terminated to avoid overwriting it.
    Tutorial cutouts are exempt and should be removed once no longer needed.

    Parameters
    ----------
    cutout_dir : str
        Cutout subdirectory relative to ``cutouts/`` (``CDIR`` in the Snakefile).
    tutorial : bool
        Whether the workflow runs in tutorial mode.

    Returns
    -------
    Callable
        Input function taking the rule wildcards and returning an empty list.
    """

    def _terminate_if_cutout_exists(w):
        cutout_fl = "cutouts/" + cutout_dir + f"{w.cutout}.nc"

        if os.path.exists(cutout_fl) and not tutorial:
            raise Exception(
                f"The requested cutout '{cutout_fl}' already exists. "
                "Disable `build_cutout` and `retrieve_cutout` to reuse it. "
                "To replace it, remove or rename the existing file before rerunning "
                "the workflow."
            )

        return []

    return _terminate_if_cutout_exists


def memory(w) -> int:
    """
    Estimate the memory (MB) required to solve a network from its wildcards.

    The estimate scales with the number of clusters and is reduced by temporal
    aggregation (``<N>h``) or segmentation (``<N>seg``) in the ``opts`` wildcard.

    Parameters
    ----------
    w : snakemake.io.Wildcards
        Rule wildcards; requires ``opts`` and ``clusters``.

    Returns
    -------
    int
        Estimated memory in MB.
    """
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
