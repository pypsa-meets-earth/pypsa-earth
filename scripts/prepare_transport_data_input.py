# -*- coding: utf-8 -*-
#
# SPDX-FileCopyrightText:  PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later

import logging

import pandas as pd
from _helpers import read_csv_nafix

logger = logging.getLogger(__name__)


def prepare_transport_data(vehicles, fallback, countries):
    """Complete downloaded vehicle stock data using the bundled fallback."""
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
