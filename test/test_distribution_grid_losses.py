# SPDX-FileCopyrightText: PyPSA-Earth and PyPSA-Eur Authors
# SPDX-License-Identifier: AGPL-3.0-or-later

from types import SimpleNamespace

import numpy as np
import pandas as pd
import prepare_sector_network as psn
import pypsa
import pytest
from solve_network import add_lossy_bidirectional_link_constraints


@pytest.mark.parametrize(
    "efficiency,gross_demand",
    [(0.97, False), (0.97, True), (1.0, False)],
)
def test_distribution_grid_losses(monkeypatch, efficiency, gross_demand):
    n = pypsa.Network()
    n.set_snapshots(pd.date_range("2023-01-01", periods=2, freq="h"))

    nodes = pd.Index(["JP0", "JP1"])

    monkeypatch.setattr(psn, "spatial", SimpleNamespace(nodes=nodes), raising=False)
    monkeypatch.setattr(
        psn,
        "options",
        {
            "transmission_efficiency": {
                "electricity distribution grid": {
                    "efficiency_static": efficiency,
                }
            },
            "solar_rooftop": {"enable": False},
            "home_battery": False,
        },
        raising=False,
    )

    costs = pd.DataFrame(
        {"fixed": [1.0], "lifetime": [40]},
        index=["electricity distribution grid"],
    )

    for node, demand in zip(nodes, [100, 30]):
        n.add("Bus", node, carrier="AC")
        n.add("Load", node, bus=node, carrier="AC", p_set=[demand, 0])

    psn.add_electricity_distribution_grid(n, costs, gross_demand)

    for node, demand in zip(nodes, [50, 80]):
        n.add("Load", node + " HV demand", bus=node, p_set=[0, demand])
        n.add(
            "Generator",
            node + " HV supply",
            bus=node,
            p_nom=200,
            p_max_pu=[1, 0],
            marginal_cost=1,
        )
        n.add(
            "Generator",
            node + " LV supply",
            bus=node + " low voltage",
            p_nom=200,
            p_max_pu=[0, 1],
            marginal_cost=1,
        )

    status, condition = n.optimize(
        solver_name="highs",
        extra_functionality=lambda n, snapshots: add_lossy_bidirectional_link_constraints(
            n
        ),
    )

    assert (status, condition) == ("ok", "optimal")

    for node, forward, reverse in zip(nodes, [100, 30], [50, 80]):
        demand = forward * efficiency if gross_demand else forward
        capacity = max(demand, reverse) / efficiency

        np.testing.assert_allclose(n.loads_t.p_set[node].iloc[0], demand)
        np.testing.assert_allclose(
            n.generators_t.p[node + " HV supply"].iloc[0],
            demand / efficiency,
        )
        np.testing.assert_allclose(
            n.generators_t.p[node + " LV supply"].iloc[1],
            reverse / efficiency,
        )

        link = node + " electricity distribution grid"

        assert n.links.at[link, "p_nom_opt"] == pytest.approx(capacity)
        assert n.links.at[link, "capital_cost"] == 1

        if efficiency < 1:
            backward = link + "-reversed"
            assert n.links.at[backward, "p_nom_opt"] == pytest.approx(capacity)
            assert n.links.at[backward, "capital_cost"] == 0
        else:
            assert link + "-reversed" not in n.links.index
