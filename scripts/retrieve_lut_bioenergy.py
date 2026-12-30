# SPDX-FileCopyrightText: PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later

"""Retrieve the selected LUT-Bioenergy scenario from Zenodo."""

import hashlib
from pathlib import Path

from _helpers import configure_logging, content_retrieve

CHECKSUMS = {
    "BAU": "8922347b985e4aba612aba4bd1e2e65d",
    "TSS": "47c729f3c29061f8be3dfc94cb0befa3",
}


if __name__ == "__main__":
    configure_logging(snakemake)

    scenario = snakemake.wildcards.biomass_scenario
    content = content_retrieve(snakemake.params.url).read()

    checksum = hashlib.md5(content, usedforsecurity=False).hexdigest()

    if checksum != CHECKSUMS[scenario]:
        raise ValueError(f"Invalid LUT-Bioenergy checksum for {scenario}.")

    output = Path(snakemake.output.workbook)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_bytes(content)
