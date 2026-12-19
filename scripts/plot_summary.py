# SPDX-FileCopyrightText:  PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Plots energy and cost summaries for solved networks.

Relevant Settings
-----------------

```yaml
costs:
  output_currency:

plotting:
  costs_max:
  costs_threshold:
  energy_max:
  energy_min:
  energy_threshold:
  tech_colors:
```

.. seealso::
    Documentation of the configuration file ``config.yaml`` at
    :ref:`costs_cf` and :ref:`plotting_cf`

Inputs
------

- ``results/{run}/summaries/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{country}/{summary}.csv``:
  Aggregated cost or energy summary table across scenarios and cluster resolutions.

Outputs
-------

- ``results/{run}/plots/summary_{summary}_elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{country}.{ext}``:
  Stacked bar chart visualizing technology cost breakdown or energy balance.

Description
-----------

Plots aggregated energy (in TWh/a) or total system costs (in billion
``costs.output_currency``/a, e.g. EUR/a) for solved networks across evaluated
planning horizons and wildcard options.
Categories falling below configurable thresholds are filtered out, and bars are
arranged in a standardized preferred order with consistent technology color
schemes.
"""

import os
from typing import Any

import matplotlib.pyplot as plt
import pandas as pd
from _helpers import configure_logging, create_logger, read_csv_nafix

logger = create_logger(__name__)


def rename_techs(label: str) -> str:
    """
    Map technology carrier labels to standardized human-readable names.

    Parameters
    ----------
    label : str
        Raw technology or carrier label from the network component.

    Returns
    -------
    str
        Standardized technology name for plotting legends.
    """
    if "H2" in label:
        label = "hydrogen storage"
    elif label == "solar":
        label = "solar PV"
    elif label == "offwind-ac":
        label = "offshore wind ac"
    elif label == "offwind-dc":
        label = "offshore wind dc"
    elif label == "onwind":
        label = "onshore wind"
    elif label in {"run_of_river", "reservoir", "PHS"}:
        label = "hydroelectricity"
    elif "battery" in label:
        label = "battery storage"

    return label


preferred_order = pd.Index(
    [
        "transmission lines",
        "hydroelectricity",
        "hydro reservoir",
        "run of river",
        "pumped hydro storage",
        "onshore wind",
        "offshore wind ac",
        "offshore wind dc",
        "solar PV",
        "solar thermal",
        "OCGT",
        "hydrogen storage",
        "battery storage",
    ]
)


def plot_costs(
    infn: str | os.PathLike, snmk: Any, fn: str | os.PathLike | None = None
) -> None:
    """
    Plot system costs broken down by technology into a stacked bar chart.

    Parameters
    ----------
    infn : str | os.PathLike
        Path to the input CSV file containing system costs breakdown.
    snmk : Any
        Snakemake object holding workflow configuration, parameters, and wildcards.
    fn : str | os.PathLike | None, default None
        Path to the output figure file. If None, figure is displayed instead of saved.
    """
    cost_df = read_csv_nafix(infn, index_col=list(range(3)), header=[1, 2, 3, 4])

    df = cost_df.groupby(cost_df.index.get_level_values(2)).sum()

    # convert to billions
    df = df / 1e9

    df = df.groupby(df.index.map(rename_techs)).sum()

    costs_threshold = snmk.config["plotting"].get("costs_threshold", 0.0)
    to_drop = df.index[df.max(axis=1) < costs_threshold]

    if not to_drop.empty:
        logger.info(
            "Dropping elements from costs dataframe:\n"
            + df.loc[to_drop].to_string()
            + "\n"
        )

    df = df.drop(to_drop)

    if not to_drop.empty:
        logger.info("Remaining elements in costs dataframe:\n" + df.to_string() + "\n")

    new_index_costs = df.index.intersection(preferred_order).append(
        df.index.difference(preferred_order)
    )

    new_columns = df.sum().sort_values().index

    fig_costs, ax = plt.subplots()
    fig_costs.set_size_inches((12, 8))

    if new_index_costs.empty:
        logger.error(
            f"No costs data to plot for country {snmk.wildcards.country}, no valid plot is generated"
        )
        # create empty file to avoid issues with snakemake
        if fn is not None:
            with open(fn, "w") as fp:
                pass
        plt.close(fig_costs)
        return

    tech_colors = snmk.config["plotting"].get("tech_colors", {})
    colors = [tech_colors.get(i, "#7f7f7f") for i in new_index_costs]

    df.loc[new_index_costs, new_columns].T.plot(
        kind="bar",
        ax=ax,
        stacked=True,
        color=colors,
    )

    handles, labels = ax.get_legend_handles_labels()

    handles.reverse()
    labels.reverse()

    costs_max = snmk.config["plotting"].get("costs_max")
    if costs_max is not None:
        ax.set_ylim([0, costs_max])

    output_currency = snmk.config.get("costs", {}).get("output_currency", "EUR")
    ax.set_ylabel(f"System Cost [{output_currency} billion per year]")

    ax.set_xlabel("")

    ax.grid(axis="y")

    ax.legend(handles, labels, ncol=4, loc="upper left")

    fig_costs.tight_layout()

    if fn is not None:
        fig_costs.savefig(fn, transparent=True)
    plt.close(fig_costs)


def plot_energy(
    infn: str | os.PathLike, snmk: Any, fn: str | os.PathLike | None = None
) -> None:
    """
    Plot energy balance broken down by technology into a stacked bar chart.

    Parameters
    ----------
    infn : str | os.PathLike
        Path to the input CSV file containing energy balances.
    snmk : Any
        Snakemake object holding workflow configuration, parameters, and wildcards.
    fn : str | os.PathLike | None, default None
        Path to the output figure file. If None, figure is displayed instead of saved.
    """
    energy_df = read_csv_nafix(infn, index_col=list(range(2)), header=[1, 2, 3, 4])

    df = energy_df.groupby(energy_df.index.get_level_values(1)).sum()

    # convert MWh to TWh
    df = df / 1e6

    df = df.groupby(df.index.map(rename_techs)).sum()

    energy_threshold = snmk.config["plotting"].get("energy_threshold", 0.0)
    to_drop = df.index[df.abs().max(axis=1) < energy_threshold]

    if not to_drop.empty:
        logger.info(
            "Dropping elements from energy dataframe:\n"
            + df.loc[to_drop].to_string()
            + "\n"
        )

    df = df.drop(to_drop)

    if not to_drop.empty:
        logger.info("Remaining elements in energy dataframe:\n" + df.to_string() + "\n")

    new_index_energy = df.index.intersection(preferred_order).append(
        df.index.difference(preferred_order)
    )

    new_columns = df.columns.sort_values()

    fig_energy, ax = plt.subplots()
    fig_energy.set_size_inches((12, 8))

    if new_index_energy.empty:
        logger.error(
            f"No energy data to plot for country {snmk.wildcards.country}, no valid plot is generated"
        )
        # create empty file to avoid issues with snakemake
        if fn is not None:
            with open(fn, "w") as fp:
                pass
        plt.close(fig_energy)
        return

    tech_colors = snmk.config["plotting"].get("tech_colors", {})
    colors = [tech_colors.get(i, "#7f7f7f") for i in new_index_energy]

    df.loc[new_index_energy, new_columns].T.plot(
        kind="bar",
        ax=ax,
        stacked=True,
        color=colors,
    )

    handles, labels = ax.get_legend_handles_labels()

    handles.reverse()
    labels.reverse()

    energy_min = snmk.config["plotting"].get("energy_min")
    energy_max = snmk.config["plotting"].get("energy_max")
    if energy_min is not None and energy_max is not None:
        ax.set_ylim([energy_min, energy_max])

    ax.set_ylabel("Energy [TWh/a]")

    ax.set_xlabel("")

    ax.grid(axis="y")

    ax.legend(handles, labels, ncol=4, loc="upper left")

    fig_energy.tight_layout()

    if fn is not None:
        fig_energy.savefig(fn, transparent=True)
    plt.close(fig_energy)


if __name__ == "__main__":
    if "snakemake" not in globals():
        from _helpers import mock_snakemake

        snakemake = mock_snakemake(
            "plot_summary",
            summary="energy",
            network="elec",
            simpl="",
            clusters="4",
            ll="c1",
            opts="Co2L-4H",
            attr="",
            ext="pdf",
            country="all",
        )
    configure_logging(snakemake)

    summary = snakemake.wildcards.summary
    try:
        func = globals()[f"plot_{summary}"]
    except KeyError as exc:
        logger.error(f"Plotting function for '{summary}' has not been defined")
        raise ValueError(
            f"Unsupported summary wildcard '{summary}'. Expected 'costs' or 'energy'."
        ) from exc

    func(
        os.path.join(snakemake.input[0], f"{summary}.csv"),
        snakemake,
        snakemake.output[0],
    )
