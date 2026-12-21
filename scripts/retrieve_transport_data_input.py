# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText:  PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later
"""
Retrieve the number-of-vehicles dataset
used by prepare_transport_data_input.py.
"""

import logging

import country_converter as coco
import pandas as pd
import requests
from _helpers import to_csv_nafix

logger = logging.getLogger(__name__)
CC = coco.CountryConverter()
# web.archive.org rejects generic browser user agents (HTTP 429), while
# Wikipedia rejects the python default ones (HTTP 403)
HEADERS = {
    "User-Agent": "pypsa-earth (https://github.com/pypsa-meets-earth/pypsa-earth)"
}


def add_iso2_country_code(df, source_col="Country"):
    """
    Converts country names or codes in `source_col` to ISO2 codes in a new
    'country' column. Cleans DataFrame by removing rows with invalid 'country' values.
    """
    df = df.copy()
    if df.empty:
        df["country"] = pd.Series(dtype=str)
        return df

    df["country"] = CC.pandas_convert(
        series=df[source_col], to="ISO2", not_found="not found"
    )
    df = df[df["country"] != "not found"]
    # Drop region names where country column contains list of countries
    df = df[df["country"].apply(lambda x: isinstance(x, str))]
    return df


def download_number_of_vehicles(fn_who, fn_wiki):
    """
    Downloads and returns the number of registered vehicles as tabular data
    from the Global Health Observatory (GHO) repository data and from Wikipedia.

    Data on the number of registered motor vehicles worldwide
    ("n_vehicles_who" and "vehicles_per_capita_wiki" datasets).
    The WHO data (indicator RS_194) is retrieved from the GHO OData API,
    see 'https://www.who.int/data/gho/info/gho-odata-api'.
    """

    def _clean_data(df):
        df = df.copy()
        df["number cars"] = pd.to_numeric(df["number cars"], errors="coerce")
        df = df.dropna(subset=["number cars"])
        df["number cars"] = df["number cars"].astype(int)
        return df

    try:
        response = requests.get(fn_who, headers=HEADERS, timeout=60)
        response.raise_for_status()
        vehicles_gho = pd.DataFrame(response.json()["value"])
        logger.info("File read successfully.")
    except Exception as e:
        logger.warning(
            f"Failed to read the file. Falling back on alternative vehicle data sources. \nError: {e}"
        )
        vehicles_gho = pd.DataFrame(
            columns=["SpatialDimType", "TimeDim", "SpatialDim", "NumericValue"]
        )

    vehicles_gho = vehicles_gho[vehicles_gho["SpatialDimType"] == "COUNTRY"]

    # Keep only the most recent record of each country
    vehicles_gho = vehicles_gho.sort_values("TimeDim").drop_duplicates(
        subset="SpatialDim", keep="last"
    )

    vehicles_gho = vehicles_gho.rename(
        columns={"SpatialDim": "Country", "NumericValue": "number cars"}
    )[["Country", "number cars"]]

    # The OData API provides ISO3 codes, which are converted to ISO2 here
    vehicles_gho = add_iso2_country_code(vehicles_gho)

    vehicles_gho = _clean_data(vehicles_gho)

    try:
        vehicles_wiki = pd.read_html(
            fn_wiki,
            match="Road motor vehicles",
            storage_options=HEADERS,
            encoding="utf8",
        )[0]
        logger.info("File read successfully.")
    except Exception as e:
        logger.warning("Failed to read the file: %s", e)
        vehicles_wiki = pd.DataFrame(columns=["Region", "Road motor vehicles"])

    vehicles_wiki.rename(
        columns={"Region": "Country", "Road motor vehicles": "number cars"},
        inplace=True,
    )

    vehicles_wiki = add_iso2_country_code(vehicles_wiki)

    vehicles_wiki = _clean_data(vehicles_wiki)

    # Add missing countries, which are available in the wikipedia source.
    missing_countries = set(vehicles_wiki["country"]) - set(vehicles_gho["country"])
    logger.info(
        f"Adding the missing countries {missing_countries} from Wikipedia source."
    )

    vehicles_wiki_to_add = vehicles_wiki[
        vehicles_wiki["country"].isin(missing_countries)
    ]

    nbr_vehicles = pd.concat([vehicles_gho, vehicles_wiki_to_add], ignore_index=True)

    return nbr_vehicles


if __name__ == "__main__":
    if "snakemake" not in globals():
        from _helpers import mock_snakemake

        snakemake = mock_snakemake("retrieve_transport_data_input")

    nbr_vehicles = download_number_of_vehicles(
        snakemake.params.url_n_vehicles_who,
        snakemake.params.url_vehicles_per_capita_wiki,
    )
    to_csv_nafix(nbr_vehicles, snakemake.output.n_vehicles_raw, index=False)
