# SPDX-FileCopyrightText: PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later

"""Utilities for country-specific bioenergy resource potentials."""

import logging

import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)

CARRIERS = ["solid_biomass", "biogas"]

# Legacy annual potentials in TWh/a, used only for missing national data.
FALLBACK_POTENTIALS = {
    "solid_biomass": 40.0,
    "biogas": 0.5,
}


def select_country_potentials(
    potentials: pd.DataFrame,
    countries: list[str],
    year: int,
    scenario: str,
) -> pd.DataFrame:
    """Select and interpolate annual national potentials in TWh/a."""
    if scenario not in {"BAU", "TSS"}:
        raise ValueError(f"Unknown LUT-Bioenergy scenario: {scenario}")

    if not 2015 <= year <= 2050:
        raise ValueError(
            f"Planning horizon {year} is outside LUT coverage (2015-2050)."
        )

    countries = pd.Index(countries).unique()

    data = potentials.loc[
        potentials["scenario"].eq(scenario) & potentials["country"].isin(countries)
    ]

    if data.duplicated(["country", "year"]).any():
        raise ValueError("Duplicate country-year biomass potentials.")

    lower = year - (year - 2015) % 5
    upper = min(lower + 5, 2050)

    def get_year(reference_year):
        values = (
            data.loc[data["year"].eq(reference_year)]
            .set_index("country")[CARRIERS]
            .reindex(countries)
        )

        return values.astype(float).where(np.isfinite(values) & values.ge(0))

    before = get_year(lower)

    if year == lower:
        selected = before.copy()
    else:
        after = get_year(upper)
        weight = (year - lower) / (upper - lower)
        selected = before * (1 - weight) + after * weight

    for carrier, fallback in FALLBACK_POTENTIALS.items():
        missing = selected[carrier].isna()

        for country in selected.index[missing]:
            logger.warning(
                "Missing or invalid LUT-Bioenergy %s potential for %s "
                "(%s, %s). Using legacy fallback of %.2f TWh/a.",
                carrier,
                country,
                scenario,
                year,
                fallback,
            )

        selected.loc[missing, carrier] = fallback

    return selected


def allocate_country_potential(
    potential: pd.Series,
    node_countries: pd.Series,
    node_to_bus: pd.Series,
) -> pd.Series:
    """Allocate annual national potentials equally among country nodes."""
    if not node_countries.index.is_unique:
        raise ValueError("Duplicate nodes in country mapping.")

    node_to_bus = node_to_bus.reindex(node_countries.index)

    if node_countries.isna().any() or node_to_bus.isna().any():
        raise ValueError("Incomplete biomass node mapping.")

    missing = node_countries.unique()
    missing = pd.Index(missing).difference(potential.index)

    if not missing.empty:
        raise ValueError(
            f"Missing biomass potentials for countries: {missing.tolist()}"
        )

    unallocated = potential.index.difference(node_countries.unique())

    if not unallocated.empty:
        raise ValueError(f"No model nodes for countries: {unallocated.tolist()}")

    counts = node_countries.value_counts()

    nodal_potential = node_countries.map(potential) / node_countries.map(counts)

    # Multiple nodes may share a single non-spatial resource bus.
    allocated = nodal_potential.groupby(node_to_bus).sum()

    if not np.isclose(allocated.sum(), potential.sum()):
        raise ValueError("Biomass potential is not conserved during allocation.")

    return allocated
