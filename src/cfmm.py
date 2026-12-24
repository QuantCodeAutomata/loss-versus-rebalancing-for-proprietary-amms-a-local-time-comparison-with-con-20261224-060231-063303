"""Constant-product pool with fee and blocks: LVR split of Section 3.1 and Appendix B."""

import numpy as np
from numba import njit, prange
from numpy.polynomial.legendre import leggauss
from numpy.typing import NDArray
from scipy.special import zeta
from scipy.stats import norm

# beta = -zeta(1/2)/sqrt(2 pi), equation (4) (scipy.special.zeta).
BETA = float(-zeta(0.5) / np.sqrt(2.0 * np.pi))


def fee_band(fee_bps: float) -> float:
    """Half-width g = -log(1 - gamma) of the no-arbitrage band, in bps of log price."""
    assert 0 <= fee_bps < 1e4
    return float(-np.log1p(-fee_bps * 1e-4) * 1e4)


def arbitrageur_share(sigma: float, block: float, fee_bps: float) -> float:
    """kappa/(1+kappa) with kappa = beta sigma sqrt(Delta) / g, equation (4)."""
    assert sigma > 0 and block > 0 and fee_bps > 0
    kappa = BETA * sigma * np.sqrt(block) / fee_band(fee_bps)
    return float(kappa / (1.0 + kappa))


@njit(cache=True, parallel=True)
def run_blocks(chi: NDArray[np.float64], returns: NDArray[np.float64], g: float) -> NDArray[np.float64]:
    """Advance the mispricing chains chi_t = log(P/p) through blocks of log returns.

    ``returns`` has shape (chains, blocks). A block ends with arbitrage when
    |chi + r| > g, which moves chi to the band edge with overshoot d = |chi + r| - g.
    ``chi`` is updated in place. Returns sums per chain of
    (d, d^2, r^2, number of arbitrages, chi_before * r).
    """
    n_chains, n_blocks = returns.shape
    assert chi.shape[0] == n_chains
    sums = np.zeros((n_chains, 5))
    for chain in prange(n_chains):
        state = chi[chain]
        sum_d = 0.0
        sum_d2 = 0.0
        sum_r2 = 0.0
        count = 0.0
        cross = 0.0
        for block in range(n_blocks):
            r = returns[chain, block]
            sum_r2 += r * r
            cross += state * r
            state += r
            d = abs(state) - g
            if d > 0.0:
                sum_d += d
                sum_d2 += d * d
                count += 1.0
                state = g if state > 0.0 else -g
        chi[chain] = state
        sums[chain, 0] = sum_d
        sums[chain, 1] = sum_d2
        sums[chain, 2] = sum_r2
        sums[chain, 3] = count
        sums[chain, 4] = cross
    return sums


def stationary_overshoot_ratio(g: float, nodes: int) -> float:
    """E[d^2] / (2 E[d]) of the block recursion without sampling, for s = 1 and band half-width g.

    Stationary law of chi: the two atoms at -g and g plus a density on (-g, g),
    discretised by Gauss-Legendre quadrature of the Gaussian transition kernel.
    """
    assert g >= 0 and nodes > 0
    points, weights = leggauss(nodes)
    states = np.concatenate(([-g], g * points, [g]))
    kernel = np.empty((states.size, states.size))
    kernel[:, 0] = norm.cdf(-g - states)
    kernel[:, 1:-1] = norm.pdf(states[1:-1] - states[:, None]) * g * weights
    kernel[:, -1] = norm.sf(g - states)
    kernel /= kernel.sum(axis=1, keepdims=True)
    system = kernel.T - np.eye(states.size)
    system[-1] = 1.0
    target = np.zeros(states.size)
    target[-1] = 1.0
    stationary = np.linalg.solve(system, target)
    mean, square = 0.0, 0.0
    for distance in (g - states, g + states):
        mean += stationary @ (norm.pdf(distance) - distance * norm.sf(distance))
        square += stationary @ ((1 + distance**2) * norm.sf(distance) - distance * norm.pdf(distance))
    return float(square / (2.0 * mean))


def split_of_lvr(sum_d: float, sum_d2: float, g: float) -> tuple[float, float]:
    """(fees, arbitrageur profit) per unit of pool value from the overshoots.

    Step C3 of Appendix B: each arbitrage pays fee g V d / 4 and earns V d^2 / 8.
    """
    return g * sum_d / 4.0, sum_d2 / 8.0


def overshoot_ratio(sum_d: float, sum_d2: float) -> float:
    """E[d^2] / (2 E[d]) from the sums of the overshoots."""
    assert sum_d > 0
    return sum_d2 / (2.0 * sum_d)


def ratio_standard_error(numerator: NDArray[np.float64], denominator: NDArray[np.float64]) -> float:
    """Standard error of sum(numerator)/sum(denominator) over independent chains (delta method)."""
    n = numerator.size
    ratio = numerator.sum() / denominator.sum()
    residual = numerator - ratio * denominator
    return float(residual.std(ddof=1) / (np.sqrt(n) * denominator.mean()))
