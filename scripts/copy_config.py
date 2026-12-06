# SPDX-FileCopyrightText:  PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Copies workflow configuration and core scripts into the run output folder.

Relevant Settings
-----------------

```yaml
run:
  name:
```

.. seealso::
    Documentation of the configuration file ``config.yaml`` at :ref:`run_cf`

Inputs
------

- ``config.yaml``: Active workflow configuration file.
- ``Snakefile``: Main Snakemake workflow definition.
- ``scripts/solve_network.py``: Network optimization script.
- ``scripts/prepare_sector_network.py``: Sector-coupled network preparation script.

Outputs
-------

- ``results/{run}/configs/``: Directory containing copies of the configuration
  and core workflow scripts for reproducibility.

Description
-----------

Archives the active ``config.yaml``, ``Snakefile``, ``solve_network.py``, and
``prepare_sector_network.py`` into the run-specific ``configs`` output folder
so that every experiment remains reproducible.
"""

import os
from shutil import copy

from _helpers import BASE_DIR

files_to_copy = {
    os.path.join(BASE_DIR, "./config.yaml"): "config.yaml",
    os.path.join(BASE_DIR, "./Snakefile"): "Snakefile",
    os.path.join(BASE_DIR, "./scripts/solve_network.py"): "solve_network.py",
    os.path.join(
        BASE_DIR, "./scripts/prepare_sector_network.py"
    ): "prepare_sector_network.py",
}


def copy_config_files(
    files: dict[str, str], target_dir: str | os.PathLike
) -> None:
    """
    Copy workflow configuration and script files into a target directory.

    Parameters
    ----------
    files : dict[str, str]
        Mapping from source file paths to destination filenames.
    target_dir : str | os.PathLike
        Destination directory where files will be copied.
    """
    os.makedirs(target_dir, exist_ok=True)
    for src, name in files.items():
        copy(src, os.path.join(target_dir, name))


if __name__ == "__main__":
    if "snakemake" not in globals():
        from _helpers import mock_snakemake

        snakemake = mock_snakemake("copy_config")

    copy_config_files(files_to_copy, snakemake.output["folder"])
