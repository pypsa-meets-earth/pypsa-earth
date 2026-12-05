# SPDX-FileCopyrightText:  PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Prepares network files with monte-carlo parameter sweeps for solving process.

Relevant Settings
-----------------

```yaml
monte_carlo:
  options:
    add_to_snakefile: false # When set to true, enables Monte Carlo sampling
    samples: 9 # number of optimizations; when using scipy, must be the square of a prime
    sampling_strategy: "chaospy" # supported packages: "chaospy", "scipy"
    seed: 42 # set seed for reproducibility
  uncertainties:
    loads_t.p_set:
      type: uniform
      args: [0, 1]
    generators_t.p_max_pu.loc[:, n.generators.carrier == "onwind"]:
      type: lognormal
      args: [1.5]
    generators_t.p_max_pu.loc[:, n.generators.carrier == "solar"]:
      type: beta
      args: [0.5, 2]
```

.. seealso::
    Documentation of the configuration file ``config.yaml`` at :ref:`monte_cf`

Inputs
------

- ``networks/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}.nc``:
  Base solved/prepared electricity network before Monte Carlo perturbations.

Outputs
-------

- ``networks/elec_s{simpl}_{clusters}_ec_l{ll}_{opts}_{planning_horizons}_{unc}.nc``:
  Perturbed network files for each Monte Carlo sample index (e.g. ``m0``, ``m1``, ...).

Description
-----------

PyPSA-Earth is deterministic, meaning a fixed set of inputs yields a fixed set of
outputs. Parameter sweeps explore output sensitivity across a multi-dimensional
uncertainty space when multiple input features vary simultaneously.

The script is split into two stages:

1. Build an experimental design ``lh`` of shape ``(SAMPLES, N_FEATURES)`` using
   either ``chaospy`` or ``scipy.stats.qmc`` (orthogonal Latin hypercube sampling)
   and rescale each column to the configured probability distribution.
2. Apply the ``{unc}`` sample row factors to the configured PyPSA network
   attributes and export the perturbed network with sampling metadata.
"""

from __future__ import annotations

from collections.abc import Iterable
from typing import Any

import chaospy
import numpy as np
import pandas as pd
import pypsa
from _helpers import configure_logging, create_logger
from scipy.stats import beta, gamma, lognorm, norm, qmc, triang
from sklearn.preprocessing import MinMaxScaler, minmax_scale

logger = create_logger(__name__)


def monte_carlo_sampling_chaospy(
    N_FEATURES: int,
    SAMPLES: int,
    uncertainties_values: Iterable[dict[str, Any]],
    seed: int | None,
    rule: str = "latin_hypercube",
) -> np.ndarray:
    """
    Create a Latin Hypercube Sample (LHS) using ``chaospy``.

    Parameters
    ----------
    N_FEATURES : int
        Number of uncertain input features (dimensions).
    SAMPLES : int
        Number of Monte Carlo samples to draw.
    uncertainties_values : Iterable[dict[str, Any]]
        Distribution specifications with ``type`` and ``args`` keys for each feature.
    seed : int | None
        Random seed for reproducibility.
    rule : str, default "latin_hypercube"
        Quasi-Monte Carlo sampling rule passed to ``chaospy.Distribution.sample``.

    Returns
    -------
    np.ndarray
        Rescaled sample matrix of shape ``(SAMPLES, N_FEATURES)``.

    Notes
    -----
    See Chaospy documentation: https://chaospy.readthedocs.io/en/master/
    """
    uniform_cube = chaospy.J(*([chaospy.Uniform(0, 1)] * N_FEATURES))
    lh = uniform_cube.sample(SAMPLES, rule=rule, seed=seed).T

    lh = rescale_distribution(lh, uncertainties_values)

    return lh


def monte_carlo_sampling_scipy(
    N_FEATURES: int,
    SAMPLES: int,
    uncertainties_values: Iterable[dict[str, Any]],
    seed: int | None,
    strength: int = 2,
    optimization: str | None = None,
) -> np.ndarray:
    """
    Create a Latin Hypercube Sample (LHS) using ``scipy.stats.qmc``.

    Parameters
    ----------
    N_FEATURES : int
        Number of uncertain input features (dimensions).
    SAMPLES : int
        Number of Monte Carlo samples to draw. For ``strength=2`` orthogonal LHS,
        this must be the square of a prime number (e.g., 9, 25, 49, 121).
    uncertainties_values : Iterable[dict[str, Any]]
        Distribution specifications with ``type`` and ``args`` keys for each feature.
    seed : int | None
        Random seed for reproducibility.
    strength : int, default 2
        Strength of the Latin hypercube (1 for classical, 2 for orthogonal array).
    optimization : str | None, default None
        Optional optimization scheme (e.g., ``"random-cd"`` or ``"lloyd"``).

    Returns
    -------
    np.ndarray
        Rescaled sample matrix of shape ``(SAMPLES, N_FEATURES)``.

    Notes
    -----
    See SciPy QMC documentation:
    https://docs.scipy.org/doc/scipy/reference/stats.qmc.html
    """
    sampler = qmc.LatinHypercube(
        d=N_FEATURES,
        strength=strength,
        optimization=optimization,
        seed=seed,
    )

    lh = sampler.random(n=SAMPLES)

    lh = rescale_distribution(lh, uncertainties_values)

    return lh


def report_discrepancy(latin_hypercube: np.ndarray) -> None:
    """
    Calculate and log the discrepancy of a Latin hypercube sample.

    Uses ``scipy.stats.qmc.discrepancy`` after scaling sample points to ``[0, 1]``
    to measure how uniformly points fill the multi-dimensional space.

    Parameters
    ----------
    latin_hypercube : np.ndarray
        Sample matrix of shape ``(SAMPLES, N_FEATURES)``.
    """
    # samples space needs to be from 0 to 1
    mm = MinMaxScaler(feature_range=(0, 1), clip=True)
    lht = mm.fit_transform(latin_hypercube)

    discrepancy = qmc.discrepancy(lht)
    logger.info(
        "Discrepancy is: %s (more details in the function documentation)", discrepancy
    )


def rescale_distribution(
    latin_hypercube: np.ndarray, uncertainties_values: Iterable[dict[str, Any]]
) -> np.ndarray:
    """
    Rescale a unit-cube Latin hypercube sample using specified distributions.

    Parameters
    ----------
    latin_hypercube : np.ndarray
        Unit-cube Latin hypercube sample array of shape ``(SAMPLES, N_FEATURES)``.
    uncertainties_values : Iterable[dict[str, Any]]
        Iterable of dictionaries containing ``type`` (distribution name) and
        ``args`` (distribution parameters) for each feature column.

    Returns
    -------
    np.ndarray
        Rescaled sample array of shape ``(SAMPLES, N_FEATURES)``.

    Raises
    ------
    ValueError
        If an unsupported distribution type is encountered.

    Notes
    -----
    Supported distributions:

    - ``"uniform"``: Rescaled to ``[lower, upper]`` bounds.
    - ``"normal"``: Inverse CDF with ``[mean, std]``.
    - ``"lognormal"``: Inverse CDF with ``[shape]``.
    - ``"triangle"``: Inverse CDF with ``[midpoint]`` in ``[0, 1]``.
    - ``"beta"``: Inverse CDF with shape parameters ``[a, b]``.
    - ``"gamma"``: Inverse CDF with ``[shape, scale]``.
    """
    for idx, value in enumerate(uncertainties_values):
        dist = value.get("type")
        params = value.get("args")

        match dist:
            case "uniform":
                l_bounds, u_bounds = params
                latin_hypercube[:, idx] = minmax_scale(
                    latin_hypercube[:, idx], feature_range=(l_bounds, u_bounds)
                )
            case "normal":
                mean, std = params
                latin_hypercube[:, idx] = norm.ppf(latin_hypercube[:, idx], mean, std)
            case "lognormal":
                shape = params[0]
                latin_hypercube[:, idx] = lognorm.ppf(latin_hypercube[:, idx], s=shape)
            case "triangle":
                mid_point = params[0]
                latin_hypercube[:, idx] = triang.ppf(latin_hypercube[:, idx], mid_point)
            case "beta":
                a, b = params
                latin_hypercube[:, idx] = beta.ppf(latin_hypercube[:, idx], a, b)
            case "gamma":
                shape, scale = params
                latin_hypercube[:, idx] = gamma.ppf(
                    latin_hypercube[:, idx], shape, scale
                )
            case _:
                raise ValueError(f"Unsupported distribution type: {dist}")

    report_discrepancy(latin_hypercube)

    return latin_hypercube


def validate_parameters(
    sampling_strategy: str | None,
    samples: int | None,
    uncertainties_values: Iterable[dict[str, Any]],
) -> None:
    """
    Validate Monte Carlo sampling strategy, sample count, and distributions.

    Parameters
    ----------
    sampling_strategy : str | None
        Sampling backend name, either ``"chaospy"`` or ``"scipy"``.
    samples : int | None
        Number of samples to generate for the simulation (positive integer).
    uncertainties_values : Iterable[dict[str, Any]]
        Iterable of distribution specifications containing ``type`` and ``args``.

    Raises
    ------
    ValueError
        If ``samples``, ``sampling_strategy``, or any distribution parameters are invalid.
    """
    valid_strategy = ["chaospy", "scipy"]
    valid_distribution = ["uniform", "normal", "lognormal", "triangle", "beta", "gamma"]

    # verifying samples and distribution_params
    if samples is None:
        raise ValueError("assign a value to samples")
    elif not isinstance(samples, int) or isinstance(samples, bool) or samples <= 0:
        raise ValueError("samples must be a positive integer")

    # verify sampling strategy
    if sampling_strategy not in valid_strategy:
        raise ValueError(
            f"Invalid sampling strategy: {sampling_strategy}. Choose from {valid_strategy}"
        )

    for value in uncertainties_values:
        dist_type = value.get("type")
        param = value.get("args")

        if dist_type is None or not param:
            raise ValueError("assign a list of parameters to distribution_params")

        if dist_type not in valid_distribution:
            raise ValueError(
                f"Unsupported Distribution: {dist_type}. Choose from {valid_distribution}"
            )

        if dist_type == "triangle":
            if len(param) != 1:
                raise ValueError(
                    f"{dist_type} distribution has to be 1 parameter [midpoint_between_0_and_1]"
                )
            elif param[0] < 0 or param[0] > 1:
                raise ValueError(
                    f"{dist_type} distribution has to have a midpoint between 0 and 1"
                )

        if dist_type in ["normal", "uniform", "beta", "gamma"] and len(param) != 2:
            raise ValueError(f"{dist_type} distribution must have 2 parameters")
        elif dist_type == "lognormal" and len(param) != 1:
            raise ValueError(f"{dist_type} must have a single parameter")

        # handling having 0 as values in beta and gamma
        if dist_type in ["beta", "gamma"]:
            if np.min(param) <= 0:
                raise ValueError(
                    f"{dist_type} distribution cannot have values lower than zero in parameters"
                )


if __name__ == "__main__":
    if "snakemake" not in globals():
        from _helpers import mock_snakemake

        snakemake = mock_snakemake(
            "monte_carlo",
            simpl="",
            clusters="6",
            ll="copt",
            opts="Co2L-4H",
            unc="m0",
        )
    configure_logging(snakemake)
    monte_carlo_config = snakemake.params.monte_carlo

    # SCENARIO INPUTS
    MONTE_CARLO_PYPSA_FEATURES = [
        k for k in monte_carlo_config["uncertainties"].keys() if k
    ]  # removes key value pairs with empty value e.g. []
    MONTE_CARLO_OPTIONS = monte_carlo_config["options"]
    N_FEATURES = len(
        MONTE_CARLO_PYPSA_FEATURES
    )  # only counts features when specified in config
    SAMPLES = MONTE_CARLO_OPTIONS.get(
        "samples"
    )  # TODO: What is the optimal sampling? Fabian Neumann answered that in "Broad ranges" paper
    SAMPLING_STRATEGY = MONTE_CARLO_OPTIONS.get("sampling_strategy")
    UNCERTAINTIES_VALUES = list(monte_carlo_config["uncertainties"].values())
    SEED = MONTE_CARLO_OPTIONS.get("seed")

    # PARAMETERS VALIDATION
    # validates the parameters supplied from config file
    validate_parameters(SAMPLING_STRATEGY, SAMPLES, UNCERTAINTIES_VALUES)

    # SCENARIO CREATION / SAMPLING STRATEGY
    if SAMPLING_STRATEGY == "scipy":
        lh = monte_carlo_sampling_scipy(
            N_FEATURES,
            SAMPLES,
            UNCERTAINTIES_VALUES,
            seed=SEED,
            strength=2,
            optimization=None,
        )
    elif SAMPLING_STRATEGY == "chaospy":
        lh = monte_carlo_sampling_chaospy(
            N_FEATURES, SAMPLES, UNCERTAINTIES_VALUES, seed=SEED, rule="latin_hypercube"
        )

    # create plot for the rescaled distributions (for development usage, commented by default)
    # import seaborn as sns
    # sns.set(style="whitegrid")
    # for idx in range(N_FEATURES):
    #     sns.displot(lh[:, idx], kde=True).set(
    #         title=f"{MONTE_CARLO_PYPSA_FEATURES[idx]}"
    #     ).figure.savefig(f"{MONTE_CARLO_PYPSA_FEATURES[idx]}.png", bbox_inches="tight")

    # MONTE-CARLO MODIFICATIONS
    n = pypsa.Network(snakemake.input[0])
    unc_wildcards = snakemake.wildcards[-1]
    i = int(unc_wildcards[1:])
    for j, k in enumerate(MONTE_CARLO_PYPSA_FEATURES):
        # this loop sets in one scenario each "i" feature assumption
        # k is the config input key "loads_t.p_set"
        # v is the lower and upper bound [0.8,1.3], that was used for lh_scaled
        # i, j interaction number to pick values of experimental setup
        # Example: n.loads_t.p_set = network.loads_t.p_set = .loads_t.p_set * lh_scaled[0,0]
        exec(f"n.{k} = n.{k} * {lh[i,j]}")
        logger.info(f"Scaled n.{k} by factor {lh[i,j]} in the {i} scenario")

    # EXPORT AND METADATA
    latin_hypercube_dict = (
        pd.DataFrame(lh).rename_axis("Nruns").add_suffix("_feature")
    ).to_dict()
    n.meta.update(latin_hypercube_dict)
    n.export_to_netcdf(snakemake.output[0])
