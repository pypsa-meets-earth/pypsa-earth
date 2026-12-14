# SPDX-FileCopyrightText: PyPSA-Earth Authors
# SPDX-License-Identifier: AGPL-3.0-or-later

"""Extract industrial process emissions from EDGAR."""

import pandas as pd


def read_edgar_industry_emissions(excel_file, reference_year):
    """Extract IPCC category 2 emissions in tCO2/year."""
    with pd.ExcelFile(excel_file) as workbook:
        if "IPCC 2006" in workbook.sheet_names:
            df = pd.read_excel(
                workbook,
                sheet_name="IPCC 2006",
                header=9,
            )
            df = df.loc[
                df["Substance"].eq("CO2") & df["fossil_bio"].eq("fossil")
            ].copy()
        elif "v6.0_EM_CO2_fossil_IPCC2006" in workbook.sheet_names:
            df = pd.read_excel(
                workbook,
                sheet_name="v6.0_EM_CO2_fossil_IPCC2006",
                header=9,
            )
        else:
            raise ValueError("Unsupported EDGAR workbook format.")

    year_column = f"Y_{reference_year}"

    if year_column not in df.columns:
        raise ValueError(f"EDGAR does not cover reference year {reference_year}.")

    columns = {
        "Country_code_A3": "country_iso3",
        "ipcc_code_2006_for_standard_report": "ipcc_code",
        "ipcc_code_2006_for_standard_report_name": "category",
        year_column: "emissions_tco2",
    }

    df = df[list(columns)].rename(columns=columns)

    df = df.loc[df["ipcc_code"].astype(str).str.startswith("2.")].copy()

    df["emissions_tco2"] = pd.to_numeric(df["emissions_tco2"], errors="raise") * 1000

    df["reference_year"] = reference_year

    if df.duplicated(["country_iso3", "ipcc_code"]).any():
        raise ValueError("Duplicate EDGAR country/IPCC categories.")

    return df.reset_index(drop=True)


def aggregate_industry_emissions(df):
    """Aggregate EDGAR process emissions into industrial groups."""
    mapping = {
        "2.A": "non-metallic minerals",
        "2.B": "chemical and petrochemical",
        "2.C": "metal industry",
        "2.D": "non-energy product use",
    }

    df = df.copy()
    df["ipcc_group"] = df["ipcc_code"].str.extract(r"^(2\.[ABCD])(?:\.|$)")
    df["industry_group"] = df["ipcc_group"].map(mapping)
    df = df.dropna(subset=["industry_group"])

    keys = ["country_iso3", "reference_year", "industry_group"]

    for key, group in df.groupby(keys):
        codes = set(group["ipcc_code"])
        if any(child.startswith(parent + ".") for parent in codes for child in codes):
            raise ValueError(f"Overlapping IPCC categories: {key}")

    result = df.groupby(keys).agg(
        emissions_tco2=("emissions_tco2", "sum"),
        observations=("emissions_tco2", "size"),
        valid_observations=("emissions_tco2", "count"),
    )

    # Do not silently interpret missing observations as zero.
    incomplete = result["observations"] != result["valid_observations"]
    result.loc[incomplete, "emissions_tco2"] = float("nan")

    return result.reset_index()


def allocate_metal_emissions(total_emissions, steel_proxy, nonferrous_proxy):
    """Allocate EDGAR metal emissions using legacy emission estimates as weights."""
    import math

    weights = {
        "iron and steel": steel_proxy,
        "non-ferrous metals": nonferrous_proxy,
    }

    if not math.isfinite(total_emissions) or total_emissions < 0:
        raise ValueError("Invalid EDGAR metal emissions.")

    if any(not math.isfinite(v) or v < 0 for v in weights.values()):
        raise ValueError("Invalid metal emission allocation weights.")

    if total_emissions == 0:
        return {key: 0.0 for key in weights}

    total_weight = sum(weights.values())

    if total_weight <= 0:
        raise ValueError(
            "Cannot allocate positive metal emissions without valid weights."
        )

    return {
        key: total_emissions * value / total_weight for key, value in weights.items()
    }


def build_process_emissions_baseline(
    emissions,
    country_iso3,
    base_year,
    growth_rates,
    steel_proxy,
    nonferrous_proxy,
):
    """Build industrial process emissions at the demand reference year."""
    import math

    country = emissions.loc[emissions["country_iso3"] == country_iso3]

    years = country["reference_year"].unique()

    if len(years) != 1:
        raise ValueError(f"Expected one EDGAR reference year for {country_iso3}.")

    reference_year = int(years[0])

    if reference_year > base_year:
        raise ValueError("EDGAR reference year cannot exceed the demand base year.")

    totals = country.set_index("industry_group")["emissions_tco2"]

    required = [
        "non-metallic minerals",
        "chemical and petrochemical",
        "metal industry",
    ]

    totals = totals.reindex(required)

    if totals.isna().any():
        raise ValueError(f"Incomplete EDGAR process emissions for {country_iso3}.")

    if any(not math.isfinite(v) or v < 0 for v in totals):
        raise ValueError(f"Invalid process emissions for {country_iso3}.")

    baseline = {
        "non-metallic minerals": totals["non-metallic minerals"],
        "chemical and petrochemical": totals["chemical and petrochemical"],
        **allocate_metal_emissions(
            totals["metal industry"],
            steel_proxy,
            nonferrous_proxy,
        ),
    }

    # Align EDGAR emissions with the industrial demand reference year.
    for sector in baseline:
        rate = float(growth_rates[sector])

        if not math.isfinite(rate) or rate <= -1:
            raise ValueError(f"Invalid industrial growth rate for {sector}.")

        baseline[sector] *= (1 + rate) ** (base_year - reference_year)

    return pd.Series(baseline, dtype=float)


def read_national_process_emissions(csv_file, country_iso3, reference_year):
    """Read disaggregated national CO2 inventory data in tonnes per year."""
    import math

    df = pd.read_csv(csv_file)

    df = df.loc[df.country_iso3.eq(country_iso3) & df.reference_year.eq(reference_year)]

    if df.empty or df.ipcc_code.duplicated().any():
        raise ValueError("Missing or duplicated national inventory records.")

    if df["source"].fillna("").str.strip().eq("").any():
        raise ValueError("Missing national inventory source.")

    values = df.set_index("ipcc_code")["emissions_tco2"].astype(float)

    if not values.map(math.isfinite).all() or values.lt(0).any():
        raise ValueError("Invalid national inventory emissions.")

    required = ["2.A", "2.B", "2.B.1", "2.C", "2.C.1"]

    if not set(required).issubset(values.index):
        raise ValueError("Incomplete national inventory categories.")

    steel = values["2.C.1"] + values.get("2.C.2", 0.0)

    nonferrous = sum(values.get(f"2.C.{i}", 0.0) for i in range(3, 8))

    if not math.isclose(
        steel + nonferrous,
        values["2.C"],
        rel_tol=1e-8,
        abs_tol=1.0,
    ):
        raise ValueError("Metal industry categories do not reconcile.")

    ammonia = values["2.B.1"]

    if ammonia > values["2.B"]:
        raise ValueError("Ammonia emissions exceed chemical industry total.")

    baseline = pd.Series(
        {
            "non-metallic minerals": values["2.A"],
            "chemical and petrochemical": values["2.B"],
            "iron and steel": steel,
            "non-ferrous metals": nonferrous,
        },
        dtype=float,
    )

    return baseline, ammonia


def get_non_energy_product_emissions(emissions, country_iso3, reference_year, method):
    """Return the reported national IPCC 2.D total, without extrapolation.

    National inputs must provide the category total explicitly; subcategories
    alone may not constitute a complete inventory. Missing observations are
    retained as NaN rather than silently interpreted as zero.
    """
    import logging
    import math

    country = emissions.loc[
        emissions.country_iso3.eq(country_iso3)
        & emissions.reference_year.eq(reference_year)
    ]
    if method == "edgar":
        rows = country.loc[country.industry_group.eq("non-energy product use")]
    elif method == "national":
        rows = country.loc[country.ipcc_code.eq("2.D")]
    else:
        raise ValueError(f"Unknown process emissions method: {method}")

    if len(rows) > 1:
        raise ValueError(f"Duplicate IPCC 2.D totals for {country_iso3}.")

    if rows.empty or pd.isna(rows.emissions_tco2.iloc[0]):
        logging.getLogger(__name__).warning(
            "No reported IPCC 2.D total for %s in %s; product-use emissions "
            "will not be represented.",
            country_iso3,
            reference_year,
        )
        return float("nan")

    value = float(rows.emissions_tco2.iloc[0])
    if not math.isfinite(value) or value < 0:
        raise ValueError(f"Invalid IPCC 2.D emissions for {country_iso3}.")
    return value


def reconcile_ammonia_demand(chemical_demand, historical_inputs):
    """Remove historical inputs represented by explicit ammonia production."""
    import math

    residual = chemical_demand.copy().astype(float)

    if "process emissions" not in historical_inputs:
        raise ValueError("Missing historical ammonia process emissions.")

    for carrier, value in historical_inputs.items():
        value = float(value)

        if not math.isfinite(value) or value < 0:
            raise ValueError(f"Invalid historical ammonia input: {carrier}")

        if carrier not in residual.index:
            raise ValueError(f"Unknown industrial carrier: {carrier}")

        if not math.isfinite(residual[carrier]) or value > residual[carrier]:
            raise ValueError(
                f"Ammonia input exceeds chemical industry total: {carrier}"
            )

        residual[carrier] -= value

    return residual


if __name__ == "__main__":
    emissions = read_edgar_industry_emissions(
        snakemake.input.edgar,
        int(snakemake.params.reference_year),
    )
    aggregate_industry_emissions(emissions).to_csv(
        snakemake.output.emissions,
        index=False,
    )
