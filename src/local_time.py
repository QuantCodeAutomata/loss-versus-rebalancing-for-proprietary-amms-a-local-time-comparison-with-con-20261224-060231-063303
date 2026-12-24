"""Local time of a discretised Brownian path and the two-atom quote of Proposition 1(b).

The window kernel works with a standard Brownian motion W on [0,1]. By Brownian
scaling X_r - X_s = a W_{(r-s)/L} with a = sigma sqrt(L), so a strike at distance h
is the level z = h/a and every value in bps is a times its standardised value.
"""

import numpy as np
from numba import njit, prange
from numpy.typing import NDArray

from src.gaussian import phi, phi_bar, psi

# Columns of the per-window output of two_atom_windows (standardised units).
STATISTICS = ("half_lt_plus", "half_lt_minus", "payoff_plus", "payoff_minus", "ito_plus", "ito_minus")


def occupation_local_time(path: NDArray[np.float64], level: float, dt: float, width: float) -> float:
    """Local time (1/w) int 1{|X_r - k| < w/2} d<X>_r of a path with d<X> = dr.

    Occupation-times formula with trapezoid weights in time. ``path`` includes
    both endpoints.
    """
    assert width > 0 and dt > 0
    inside = (np.abs(path - level) < width / 2.0).astype(float)
    return float((inside.sum() - 0.5 * (inside[0] + inside[-1])) * dt / width)


def tanaka_local_time(path: NDArray[np.float64], level: float) -> float:
    """Local time as the Tanaka residual 2 [(X_t-k)^+ - (X_s-k)^+ - sum 1{X>k} dX]."""
    gain = np.sum((path[:-1] > level) * np.diff(path))
    return float(2.0 * (max(path[-1] - level, 0.0) - max(path[0] - level, 0.0) - gain))


@njit(cache=True)
def _window_statistics(
    path: NDArray[np.float64], z: float, width: float, out: NDArray[np.float64]
) -> None:
    """Fill ``out`` with STATISTICS of one window for strikes K± = ±z.

    The reversible quote of Assumption A3 holds 1{X < K-} - 1{X >= K+}; the Ito
    sums int 1{X >= K+} dX and int 1{X < K-} dX use the left end of each step.
    """
    n_steps = path.shape[0] - 1
    occupation_plus = 0.0
    occupation_minus = 0.0
    ito_plus = 0.0
    ito_minus = 0.0
    half = 0.5 * width
    for i in range(n_steps + 1):
        value = path[i]
        weight = 0.5 if (i == 0 or i == n_steps) else 1.0
        if abs(value - z) < half:
            occupation_plus += weight
        if abs(value + z) < half:
            occupation_minus += weight
        if i < n_steps:
            if value >= z:
                ito_plus += path[i + 1] - value
            if value < -z:
                ito_minus += path[i + 1] - value
    scale = 0.5 / (n_steps * width)
    out[0] = occupation_plus * scale
    out[1] = occupation_minus * scale
    out[2] = max(path[n_steps] - z, 0.0)
    out[3] = max(-z - path[n_steps], 0.0)
    out[4] = ito_plus
    out[5] = ito_minus


@njit(cache=True, parallel=True)
def two_atom_windows(
    increments: NDArray[np.float64], z_levels: NDArray[np.float64], stride: int, bandwidth_steps: float
) -> NDArray[np.float64]:
    """Per-window STATISTICS for every strike distance on a grid of ``stride`` fine steps.

    ``increments`` has shape (windows, fine_steps) with variance 1/fine_steps each.
    Returns an array (windows, levels, len(STATISTICS)). The occupation band width is
    ``bandwidth_steps`` standard deviations of one step of the used grid.

    The reversible-quote LVR of Proposition 1(b) is half_lt_plus + half_lt_minus; its
    portfolio-accounting value R - V(X) is payoff_plus + payoff_minus - ito_plus
    + ito_minus. Per side, Tanaka's formula gives (1/2) Lambda^{K+} =
    payoff_plus - ito_plus and (1/2) Lambda^{K-} = payoff_minus + ito_minus.
    """
    n_windows, n_fine = increments.shape
    assert n_fine % stride == 0
    n_steps = n_fine // stride
    width = bandwidth_steps * np.sqrt(1.0 / n_steps)
    result = np.empty((n_windows, z_levels.shape[0], 6))
    for window in prange(n_windows):
        path = np.zeros(n_steps + 1)
        value = 0.0
        for i in range(n_fine):
            value += increments[window, i]
            if (i + 1) % stride == 0:
                path[(i + 1) // stride] = value
        for level in range(z_levels.shape[0]):
            _window_statistics(path, z_levels[level], width, result[window, level])
    return result


def two_atom_variances(z: float) -> tuple[float, float]:
    """Exact variances, in units of a^2, of (1/2) Lambda^{K+} and of (X_u - K+)^+.

    Lambda^{K+} has the law a (|Z| - z)^+ and (X_u - K+)^+ the law a (Z - z)^+.
    """
    second = float((1.0 + z**2) * phi_bar(z) - z * phi(z))
    mean = float(psi(z))
    return second / 2.0 - mean**2, second - mean**2


def cumulative_two_atom_lvr(
    path: NDArray[np.float64], h: float, dt: float, width: float
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """LVR_t of the reversible quote along one path (X_s = path[0], d<X> = dr).

    Returns (local-time value (1/2)(Lambda^{K+} + Lambda^{K-}), accounting value
    R_t - V(X_t)), both of the length of ``path``.
    """
    relative = path - path[0]
    inside = (0.5 / width) * (
        (np.abs(relative - h) < width / 2).astype(float) + (np.abs(relative + h) < width / 2)
    )
    local_time = np.concatenate(([0.0], np.cumsum((inside[1:] + inside[:-1]) / 2.0) * dt))
    holdings = (relative < -h).astype(float) - (relative >= h)
    gain = np.concatenate(([0.0], np.cumsum(holdings[:-1] * np.diff(relative))))
    accounting = gain + np.maximum(relative - h, 0.0) + np.maximum(-h - relative, 0.0)
    return local_time, accounting
