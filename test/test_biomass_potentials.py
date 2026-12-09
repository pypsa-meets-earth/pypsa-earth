# SPDX-FileCopyrightText: PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later

import numpy as np
import pandas as pd
import pytest
from biomass_potentials import (
    allocate_country_potential,
    select_country_potentials,
)


@pytest.fixture
def potentials():
    return pd.DataFrame(
        [
            ("BAU", "JP", 2020, 100, 5),
            ("BAU", "JP", 2025, 150, 10),
            ("BAU", "JP", 2050, 200, 15),
            ("BAU", "DE", 2020, 200, 20),
            ("BAU", "DE", 2025, 300, 30),
            ("TSS", "JP", 2020, 100, 5),
            ("TSS", "JP", 2025, 50, 8),
        ],
        columns=["scenario", "country", "year", "solid_biomass", "biogas"],
    )


@pytest.mark.parametrize(
    "scenario,year,solid,biogas",
    [
        ("BAU", 2020, 100, 5),
        ("BAU", 2023, 130, 8),
        ("BAU", 2025, 150, 10),
        ("BAU", 2050, 200, 15),
        ("TSS", 2023, 70, 6.8),
    ],
)
def test_temporal_selection(potentials, scenario, year, solid, biogas):
    result = select_country_potentials(potentials, ["JP"], year, scenario)
    assert result.loc["JP", "solid_biomass"] == pytest.approx(solid)
    assert result.loc["JP", "biogas"] == pytest.approx(biogas)


@pytest.mark.parametrize(
    "country,year,scenario",
    [
        ("JP", 2010, "BAU"),
        ("JP", 2055, "BAU"),
        ("JP", 2023, "invalid"),
    ],
)
def test_invalid_selection(potentials, country, year, scenario):
    with pytest.raises(ValueError):
        select_country_potentials(potentials, [country], year, scenario)


@pytest.mark.parametrize("value", [np.nan, np.inf, -1])
def test_invalid_potential_fallback(potentials, value, caplog):
    potentials["solid_biomass"] = potentials["solid_biomass"].astype(float)
    potentials.loc[0, "solid_biomass"] = value

    result = select_country_potentials(potentials, ["JP"], 2023, "BAU")

    assert result.loc["JP", "solid_biomass"] == pytest.approx(40)
    assert result.loc["JP", "biogas"] == pytest.approx(8)
    assert "fallback" in caplog.text


@pytest.mark.parametrize(
    "country,year,scenario",
    [
        ("ZM", 2030, "BAU"),
        ("DE", 2023, "TSS"),
    ],
)
def test_missing_country_fallback(potentials, country, year, scenario, caplog):
    result = select_country_potentials(potentials, [country], year, scenario)

    assert result.loc[country, "solid_biomass"] == pytest.approx(40)
    assert result.loc[country, "biogas"] == pytest.approx(0.5)
    assert "fallback" in caplog.text


def test_zero_potential(potentials, caplog):
    potentials.loc[0, "solid_biomass"] = 0

    result = select_country_potentials(potentials, ["JP"], 2020, "BAU")

    assert result.loc["JP", "solid_biomass"] == 0
    assert "fallback" not in caplog.text


@pytest.mark.parametrize("spatial", [True, False])
@pytest.mark.parametrize("carrier", ["solid_biomass", "biogas"])
def test_multicountry_allocation(potentials, spatial, carrier):
    national = select_country_potentials(potentials, ["JP", "DE"], 2023, "BAU")

    countries = pd.Series(
        ["JP", "JP", "DE"],
        index=["JP0", "JP1", "DE0"],
    )

    if spatial:
        buses = countries.index.to_series() + " " + carrier
    else:
        buses = pd.Series("Earth " + carrier, index=countries.index)

    result = allocate_country_potential(national[carrier], countries, buses)

    assert result.sum() == pytest.approx(national[carrier].sum())

    if spatial:
        assert result[f"JP0 {carrier}"] == pytest.approx(
            national.loc["JP", carrier] / 2
        )
        assert result[f"DE0 {carrier}"] == pytest.approx(national.loc["DE", carrier])
    else:
        assert len(result) == 1


def test_extract_lut_workbook(tmp_path):
    from build_biomass_potentials import extract_potentials
    from openpyxl import Workbook

    path = tmp_path / "lut.xlsx"
    wb = Workbook()
    ws = wb.active
    ws.title = "Total_Potential"

    for row, country in enumerate(
        ["Congo", "Republic of the Congo", "Namibia"], start=9
    ):
        ws.cell(row, 1, "SSA")
        ws.cell(row, 2, country)

        for i in range(8):
            ws.cell(row, 3 + i, 10)
            ws.cell(row, 12 + i, 5)
            ws.cell(row, 21 + i, 20)
            ws.cell(row, 30 + i, 15)
            ws.cell(row, 39 + i, 50)

    wb.save(path)
    wb.close()

    result = extract_potentials(path, "TSS")

    assert len(result) == 24
    assert set(result.country) == {"CG", "CD", "NA"}
    assert set(result.year) == set(range(2015, 2051, 5))
    assert result.solid_biomass.eq(30).all()
    assert result.biogas.eq(5).all()
    assert result.municipal_solid_waste.eq(15).all()
    assert result.total.eq(50).all()

    csv = tmp_path / "lut.csv"
    result.to_csv(csv, index=False)

    restored = pd.read_csv(csv, keep_default_na=False, na_values=[""])

    assert "NA" in restored.country.values
