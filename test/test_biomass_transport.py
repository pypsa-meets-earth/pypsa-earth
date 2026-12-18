# SPDX-FileCopyrightText: PyPSA-Earth Authors
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Regression tests for geographically constrained biomass transport."""

from types import SimpleNamespace

import geopandas as gpd
import pandas as pd
import pytest
from biomass_transport import build_biomass_transport_corridors
from shapely.geometry import box


def make_buses(coords):
    """Create named model locations."""
    return pd.DataFrame(
        coords, columns=["x", "y"], index=[f"JP{i}" for i in range(len(coords))]
    )


def make_regions(polygons, names):
    """Create onshore shapes indexed by location."""
    return gpd.GeoSeries(polygons, index=names, crs="EPSG:4326")


def pairs(corridors):
    """Return directed endpoint pairs."""
    return set(zip(corridors.bus0, corridors.bus1))


def test_islands_and_mainland():
    buses = make_buses([(0.5, 0.5), (1.5, 0.5), (4.5, 0.5)])
    regions = make_regions(
        [box(0, 0, 1, 1), box(1, 0, 2, 1), box(4, 0, 5, 1)], buses.index
    )
    corridors = build_biomass_transport_corridors(buses, regions, length_factor=1.25)
    assert pairs(corridors) == {
        ("JP0", "JP1"),
        ("JP1", "JP0"),
        ("JP1", "JP2"),
        ("JP2", "JP1"),
    }


@pytest.mark.parametrize("limit, expected", [(100, 2), (250, 4), (float("inf"), 4)])
def test_offshore_limit(limit, expected):
    buses = make_buses([(0.5, 0.5), (1.5, 0.5), (4.5, 0.5)])
    regions = make_regions(
        [box(0, 0, 1, 1), box(1, 0, 2, 1), box(4, 0, 5, 1)], buses.index
    )
    offshore = make_regions([box(2, 0, 4, 1)], ["sea"])
    corridors = build_biomass_transport_corridors(
        buses,
        regions,
        max_offshore_distance=limit,
        offshore_shapes=offshore,
    )
    assert len(corridors) == expected
    assert ("JP0", "JP1") in pairs(corridors)


def test_antimeridian_landmass():
    buses = make_buses([(179.5, 0.5), (-179.5, 0.5)])
    regions = make_regions([box(179, 0, 180, 1), box(-180, 0, -179, 1)], buses.index)
    corridors = build_biomass_transport_corridors(buses, regions)
    assert len(corridors) == 2
    assert corridors.length.tolist() == pytest.approx([111.19, 111.19], abs=0.1)


@pytest.mark.parametrize("limit, expected", [(50, 0), (150, 2)])
def test_antimeridian_offshore(limit, expected):
    buses = make_buses([(179, 0.5), (-179, 0.5)])
    regions = make_regions(
        [box(178.5, 0, 179.5, 1), box(-179.5, 0, -178.5, 1)], buses.index
    )
    offshore = make_regions(
        [box(179.5, 0, 180, 1), box(-180, 0, -179.5, 1)], ["east", "west"]
    )
    corridors = build_biomass_transport_corridors(
        buses,
        regions,
        max_offshore_distance=limit,
        offshore_shapes=offshore,
    )
    assert len(corridors) == expected


def test_coastal_centroid_and_unmapped_bus():
    buses = make_buses([(3, 0.5), (1.5, 0.5), (10, 0.5)])
    regions = make_regions([box(0, 0, 1, 1), box(1, 0, 2, 1)], buses.index[:2])
    corridors = build_biomass_transport_corridors(buses, regions)
    assert pairs(corridors) == {
        ("JP0", "JP1"),
        ("JP1", "JP0"),
        ("JP1", "JP2"),
        ("JP2", "JP1"),
    }
    length = corridors.loc[
        corridors.bus0.eq("JP0") & corridors.bus1.eq("JP1"), "length"
    ].iloc[0]
    assert length == pytest.approx(111.19, abs=0.1)


def test_missing_offshore_shapes():
    buses = make_buses([(0.5, 0.5), (4.5, 0.5)])
    regions = make_regions([box(0, 0, 1, 1), box(4, 0, 5, 1)], buses.index)
    with pytest.raises(ValueError, match="requires offshore shapes"):
        build_biomass_transport_corridors(buses, regions, max_offshore_distance=100)


def test_network_links(tmp_path, monkeypatch):
    pypsa = pytest.importorskip("pypsa")
    import prepare_sector_network as psn

    buses = make_buses([(0.5, 0.5), (1.5, 0.5), (4.5, 0.5)])
    regions = make_regions(
        [box(0, 0, 1, 1), box(1, 0, 2, 1), box(4, 0, 5, 1)], buses.index
    )
    path = tmp_path / "regions.geojson"
    gpd.GeoDataFrame(
        {"name": buses.index}, geometry=regions.to_numpy(), crs=regions.crs
    ).to_file(path)
    cost_path = tmp_path / "costs.csv"
    pd.Series({"JP": 0.2}, name="cost").to_csv(cost_path)
    biomass_buses = buses.index + " solid biomass"
    n = pypsa.Network()
    n.add("Bus", buses.index, x=buses.x, y=buses.y)
    n.add("Bus", biomass_buses, carrier="solid biomass")
    monkeypatch.setattr(
        psn,
        "spatial",
        SimpleNamespace(
            biomass=SimpleNamespace(
                df=pd.DataFrame({"nodes": biomass_buses}, index=buses.index)
            )
        ),
    )
    monkeypatch.setattr(psn, "countries", ["JP"], raising=False)
    monkeypatch.setattr(
        psn,
        "snakemake",
        SimpleNamespace(
            input=SimpleNamespace(biomass_transport_costs=cost_path, shapes_path=path),
            config={"lines": {"length_factor": 1.25}},
            params=SimpleNamespace(
                sector_options={"biomass_transport_default_cost": 0.1}
            ),
        ),
        raising=False,
    )
    psn.add_biomass_transport(n)
    links = n.links
    assert pairs(links) == {
        (biomass_buses[0], biomass_buses[1]),
        (biomass_buses[1], biomass_buses[0]),
        (biomass_buses[1], biomass_buses[2]),
        (biomass_buses[2], biomass_buses[1]),
    }
    assert not links.p_nom_extendable.any()
    assert links.p_nom.eq(5e4).all()
    assert links.capital_cost.eq(0).all()
    assert links.marginal_cost.tolist() == pytest.approx((0.2 * links.length).tolist())
