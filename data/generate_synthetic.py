"""Synthetic data of the experiments: seeded Gaussian increments and arrival times.

Every generator is derived from the base seed and a tuple of integer keys, so a
chunk of data does not depend on the order in which chunks are generated.
"""

import numpy as np
from numpy.typing import NDArray

from src import config


def make_rng(*keys: int) -> np.random.Generator:
    """Generator of the stream identified by ``keys`` under the base seed."""
    return np.random.default_rng([config.SEED, *keys])


def standard_normals(rng: np.random.Generator, size: int | tuple[int, ...]) -> NDArray[np.float64]:
    """Independent N(0,1) draws."""
    return rng.standard_normal(size)


def brownian_increments(
    rng: np.random.Generator, n_paths: int, n_steps: int, horizon: float = 1.0, sigma: float = 1.0
) -> NDArray[np.float64]:
    """Increments sigma (W_{r+dt} - W_r) of shape (n_paths, n_steps) on [0, horizon]."""
    assert n_paths > 0 and n_steps > 0 and horizon > 0 and sigma > 0
    return sigma * np.sqrt(horizon / n_steps) * rng.standard_normal((n_paths, n_steps))


def brownian_path(
    rng: np.random.Generator, n_steps: int, horizon: float = 1.0, sigma: float = 1.0
) -> NDArray[np.float64]:
    """One path X_0 = 0, ..., X_T of X = sigma W (Assumption A1), length n_steps + 1."""
    increments = brownian_increments(rng, 1, n_steps, horizon, sigma)[0]
    return np.concatenate(([0.0], np.cumsum(increments)))


def uniform_arrival_times(rng: np.random.Generator, lag: float, size: int) -> NDArray[np.float64]:
    """Arrival times uniform on (0, lag] (Corollary 1)."""
    assert lag > 0 and size > 0
    return lag * (1.0 - rng.random(size))


def lognormal_scale(rng: np.random.Generator, mean: float, cv: float, size: int) -> NDArray[np.float64]:
    """Random window standard deviation a with the given mean and coefficient of variation."""
    assert mean > 0 and cv > 0
    variance = np.log1p(cv**2)
    return rng.lognormal(np.log(mean) - variance / 2.0, np.sqrt(variance), size)


def uniform_mispricing(rng: np.random.Generator, half_width: float, size: int) -> NDArray[np.float64]:
    """Initial mispricing chi_0 uniform on the no-arbitrage band [-g, g]."""
    assert half_width >= 0 and size > 0
    return half_width * (2.0 * rng.random(size) - 1.0)
