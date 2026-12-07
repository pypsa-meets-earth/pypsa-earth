# SPDX-FileCopyrightText:  PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Write option files (configs) for the Continuous Integration tests.

Relevant Settings
-----------------

None (configured via Snakemake rule inputs and outputs).

Inputs
------

- ``config.tutorial.yaml``: Base tutorial configuration containing all default options.
- ``test/config.*.yaml``: Scenario-specific override files containing only
  key/value differences from ``config.tutorial.yaml``.

Outputs
-------

- ``test/tmp/config.*.yaml``: Merged test configuration files ready for CI runs.

Description
-----------

The ``config.tutorial.yaml`` file defines all available options, while
``test/*`` configuration files specify only keys that differ from the tutorial
defaults. This script recursively merges each override file into a deep copy
of the base configuration and writes the resulting YAML files for CI testing.
"""

import collections.abc
import copy
from pathlib import Path
from typing import Any

from ruamel.yaml import YAML


def update(
    d: dict[str, Any], u: collections.abc.Mapping[str, Any]
) -> dict[str, Any]:
    """
    Recursively merge mapping ``u`` into dictionary ``d``.

    Parameters
    ----------
    d : dict[str, Any]
        Target dictionary to update in place.
    u : collections.abc.Mapping[str, Any]
        Source mapping whose nested keys overwrite or extend ``d``.

    Returns
    -------
    dict[str, Any]
        Updated dictionary ``d``.
    """
    for k, v in u.items():
        if isinstance(v, collections.abc.Mapping):
            d[k] = update(d.get(k, {}), v)
        else:
            d[k] = v
    return d


def _parse_inputconfig(
    input_config: dict[str, Any] | str | Path, yaml: YAML
) -> dict[str, Any]:
    """
    Parse an input configuration dictionary or YAML file path into a dictionary.

    Parameters
    ----------
    input_config : dict[str, Any] | str | Path
        Configuration dictionary or path to a YAML file.
    yaml : YAML
        Configured ``ruamel.yaml.YAML`` loader instance.

    Returns
    -------
    dict[str, Any]
        Parsed configuration dictionary.
    """
    if isinstance(input_config, dict):
        return input_config

    if isinstance(input_config, str):
        input_config = Path(Path.cwd(), input_config)

    with open(input_config) as fp:
        return yaml.load(fp)


def create_test_config(
    default_config: dict[str, Any] | str | Path,
    diff_config: dict[str, Any] | str | Path,
    output_path: str | Path,
) -> dict[str, Any]:
    """
    Merge a difference configuration into a default configuration and save to YAML.

    Parameters
    ----------
    default_config : dict[str, Any] | str | Path
        Base configuration dictionary or path to a YAML file.
    diff_config : dict[str, Any] | str | Path
        Override configuration dictionary or path to a YAML file.
    output_path : str | Path
        Destination path where the merged YAML configuration is written.

    Returns
    -------
    dict[str, Any]
        Merged configuration dictionary.
    """
    # Load yaml files
    yaml = YAML()

    default_config = _parse_inputconfig(default_config, yaml)
    diff_config = _parse_inputconfig(diff_config, yaml)

    # create updated yaml
    merged_config = update(copy.deepcopy(default_config), diff_config)

    # Output path
    if isinstance(output_path, str):
        output_path = Path(Path.cwd(), output_path)

    # Save file
    yaml.dump(merged_config, output_path)

    return merged_config


if __name__ == "__main__":
    if "snakemake" not in globals():
        from _helpers import mock_snakemake

        snakemake = mock_snakemake("build_test_configs")

    # Input paths
    fp_baseconfig = snakemake.input.base_config
    fp_update_file_list = snakemake.input.update_file_list
    fp_output_file_list = snakemake.output.tmp_test_configs

    for finput, foutput in zip(fp_update_file_list, fp_output_file_list):
        create_test_config(fp_baseconfig, finput, foutput)
