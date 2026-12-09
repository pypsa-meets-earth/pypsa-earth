# SPDX-FileCopyrightText: PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later

"""Extract national annual potentials from LUT-Bioenergy workbooks."""

import logging
from pathlib import Path

import country_converter as coco
import numpy as np
import pandas as pd
from openpyxl import load_workbook

logger = logging.getLogger(__name__)

YEARS = range(2015, 2051, 5)

COLUMNS = {
    "crop_residues": 2,
    "biogas": 11,
    "forest_biomass": 20,
    "municipal_solid_waste": 29,
    "total": 38,
}

COUNTRY_ALIASES = {
    "Quatar": "QA",
    "UAE": "AE",
    "Timor Latse": "TL",
    "WB&GS and P": "PS",
    # Country identities verified against the LUT population sheets.
    "Congo": "CG",
    "Republic of the Congo": "CD",
}


def extract_potentials(path, scenario):
    """Return national resource potentials in TWh per year."""
    wb = load_workbook(path, read_only=True, data_only=True)

    try:
        rows = list(
            wb["Total_Potential"].iter_rows(
                min_row=8,
                max_col=46,
                values_only=True,
            )
        )
    finally:
        wb.close()

    records = []

    for row in rows:
        region, name = row[:2]

        if not isinstance(name, str) or not name.strip():
            continue

        name = name.strip()

        country = COUNTRY_ALIASES.get(name)

        if country is None:
            country = coco.convert(names=name, to="ISO2", not_found="UNMAPPED")

        if country == "UNMAPPED":
            logger.warning("Unmapped LUT country: %s", name)
            continue

        for i, year in enumerate(YEARS):
            record = {
                "scenario": scenario,
                "country": country,
                "country_name": name,
                "region": region,
                "year": year,
            }

            for resource, offset in COLUMNS.items():
                value = row[offset + i]

                if (
                    isinstance(value, (int, float))
                    and np.isfinite(value)
                    and value >= 0
                ):
                    record[resource] = float(value)
                else:
                    record[resource] = np.nan

            record["solid_biomass"] = record["crop_residues"] + record["forest_biomass"]

            records.append(record)

    df = pd.DataFrame(records)

    if df.empty:
        raise ValueError(f"No LUT-Bioenergy records extracted for {scenario}.")

    if df.duplicated(["country", "year"]).any():
        duplicates = df.loc[
            df.duplicated(["country", "year"], keep=False),
            "country_name",
        ].unique()

        raise ValueError(f"Duplicate LUT country mappings: {duplicates}")

    resources = [
        "crop_residues",
        "forest_biomass",
        "biogas",
        "municipal_solid_waste",
    ]

    complete = df[resources + ["total"]].notna().all(axis=1)

    if not np.allclose(
        df.loc[complete, resources].sum(axis=1),
        df.loc[complete, "total"],
        rtol=1e-6,
        atol=1e-6,
    ):
        raise ValueError("Inconsistent LUT-Bioenergy resource totals.")

    return df.sort_values(["country", "year"]).reset_index(drop=True)


if __name__ == "__main__":
    df = extract_potentials(
        snakemake.input.workbook,
        snakemake.wildcards.biomass_scenario,
    )

    output = Path(snakemake.output.potentials)
    output.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(output, index=False)
