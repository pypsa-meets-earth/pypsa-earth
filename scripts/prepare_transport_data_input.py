# -*- coding: utf-8 -*-
#
# SPDX-FileCopyrightText:  PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later
"""
Prepares the country-level number of registered vehicles used as input to
the land transport sector.

Relevant Settings
-----------------

```yaml
countries:
```

Inputs
------

- ``data/n_vehicles_raw.csv``: number of registered vehicles per country (ISO2 code), retrieved by the ``retrieve_transport_data_input`` rule from the WHO Global Health Observatory, completed with Wikipedia data.
- ``data/temp_hard_coded/transport_data.csv``: bundled fallback with the number of cars per country.

Outputs
-------

- ``resources/transport_data.csv``: number of registered cars per country (ISO2 code), used as input to :mod:`prepare_transport_data`.

Description
-----------

The retrieved vehicle counts are completed with the bundled fallback for
countries that are missing from the retrieved data. If the retrieved data is
empty, the fallback is used as is. An error is raised if any of the
configured ``countries`` still has no vehicle stock data.
"""

import logging

import pandas as pd
from _helpers import read_csv_nafix

logger = logging.getLogger(__name__)


def prepare_transport_data(
    vehicles: pd.DataFrame, fallback: pd.DataFrame, countries: list[str]
) -> pd.DataFrame:
    """
    Complete retrieved vehicle stock data using the bundled fallback.

    Parameters
    ----------
    vehicles : pd.DataFrame
        Retrieved vehicle stock with 'country' (ISO2 code) and 'number cars'
        columns.
    fallback : pd.DataFrame
        Bundled vehicle stock with 'country' (ISO2 code) and 'number cars'
        columns.
    countries : list[str]
        ISO2 codes of the countries that must be covered.

    Returns
    -------
    pd.DataFrame
        Number of cars per country, with 'country' and 'number cars' columns.
        Retrieved values take precedence over the fallback.

    Raises
    ------
    ValueError
        If any country in ``countries`` has no vehicle stock data in either
        source.
    """
    vehicles = vehicles.set_index("country")["number cars"].dropna()
    fallback = fallback.set_index("country")["number cars"].dropna()

    missing = pd.Index(countries).difference(vehicles.index)

    if not missing.empty:
        logger.info("Using fallback vehicle data for: %s", missing.tolist())

    transport = fallback if vehicles.empty else vehicles.combine_first(fallback)

    missing = pd.Index(countries).difference(transport.index)
    if not missing.empty:
        raise ValueError(f"Missing vehicle stock data for: {missing.tolist()}")

    return transport.rename_axis("country").reset_index()


if __name__ == "__main__":
    if "snakemake" not in globals():
        from _helpers import mock_snakemake

        snakemake = mock_snakemake("prepare_transport_data_input")

    transport = prepare_transport_data(
        read_csv_nafix(snakemake.input.n_vehicles_raw),
        read_csv_nafix(snakemake.input.fallback),
        snakemake.params.countries,
    )

    transport.to_csv(snakemake.output.transport_data_input, index=False)
