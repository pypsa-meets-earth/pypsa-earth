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
        projected_iso3 = {
            row[4]
            for row in wb["FAO_Data_2025_2050"].iter_rows(
                min_row=2, max_col=10, values_only=True
            )
            if isinstance(row[4], str)
            and len(row[4]) == 3
            and row[1] in {"Crop yield", "Harvested area"}
            and row[9] in {2030, 2035, 2040, 2050}
        }
    finally:
        wb.close()

    country_codes = coco.CountryConverter().data
    projected_countries = set(
        country_codes.loc[country_codes["ISO3"].isin(projected_iso3), "ISO2"]
    )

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

                if isinstance(value, (int, float)) and np.isfinite(value):
                    record[resource] = float(value)
                else:
                    record[resource] = np.nan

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

    # Negative forest potentials originate from inconsistent apparent wood consumption.
    # Validate the original totals before correcting the nonphysical values.
    negative = df["forest_biomass"] < 0

    if negative.any():
        logger.warning(
            "Setting negative LUT forest biomass potentials to zero in %s "
            "for %s (%d country-year records).",
            scenario,
            ", ".join(sorted(df.loc[negative, "country_name"].unique())),
            negative.sum(),
        )
        df.loc[negative, "forest_biomass"] = 0.0
        df.loc[negative, "total"] = df.loc[negative, resources].sum(
            axis=1, min_count=len(resources)
        )

    if df[resources + ["total"]].lt(0).any().any():
        raise ValueError("Unexpected negative LUT-Bioenergy potentials.")

    # Missing FAO projections are represented as zeros in the LUT workbooks.
    historical = df.loc[df["year"].eq(2020)].set_index("country")["crop_residues"]
    future = df["year"].gt(2020)
    zero_projections = (
        df.loc[future]
        .groupby("country")["crop_residues"]
        .agg(lambda values: values.eq(0).all())
    )

    candidates = historical.index[
        historical.gt(0) & zero_projections.reindex(historical.index)
    ]

    missing = candidates.difference(projected_countries)
    inconsistent = candidates.intersection(projected_countries)

    if not inconsistent.empty:
        logger.warning(
            "Zero LUT crop residue potentials despite available FAO projections "
            "in %s for %s. Retaining published values.",
            scenario,
            ", ".join(inconsistent),
        )

    fallback = future & df["country"].isin(missing)

    if fallback.any():
        logger.warning(
            "Missing FAO crop projections in %s for %s. "
            "Holding 2020 crop residue potentials constant.",
            scenario,
            ", ".join(missing),
        )
        df.loc[fallback, "crop_residues"] = df.loc[fallback, "country"].map(historical)
        df.loc[fallback, "total"] = df.loc[fallback, resources].sum(
            axis=1, min_count=len(resources)
        )

    df["solid_biomass"] = df["crop_residues"] + df["forest_biomass"]

    return df.sort_values(["country", "year"]).reset_index(drop=True)


if __name__ == "__main__":
    if "snakemake" not in globals():
        from _helpers import mock_snakemake

        snakemake = mock_snakemake(
            "build_biomass_potentials",
            biomass_scenario="BAU",
        )

    df = extract_potentials(
        snakemake.input.workbook,
        snakemake.wildcards.biomass_scenario,
    )

    output = Path(snakemake.output.potentials)
    output.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(output, index=False)
