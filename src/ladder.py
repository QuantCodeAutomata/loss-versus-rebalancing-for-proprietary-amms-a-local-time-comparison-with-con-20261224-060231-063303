"""Static quote ladder against the MMRZ value of a continuous depth profile (Proposition 1(d))."""

import numpy as np
from numpy.typing import ArrayLike, NDArray

from src import config


def depth_density(k: ArrayLike) -> NDArray[np.float64]:
    """Test depth |x'(k)| = (3/4)(1 - (k/S)^2)/S on [-S, S]; continuous, compactly supported."""
    u = np.asarray(k, dtype=float) / config.EXP3_SUPPORT
    return np.where(np.abs(u) < 1.0, 0.75 * (1.0 - u**2), 0.0) / config.EXP3_SUPPORT


def holdings(k: ArrayLike) -> NDArray[np.float64]:
    """Non-increasing C^1 holding function x with x' = -depth_density, x = +/- 1/2 outside."""
    u = np.clip(np.asarray(k, dtype=float) / config.EXP3_SUPPORT, -1.0, 1.0)
    return -0.75 * (u - u**3 / 3.0)


def ladder_strikes(mesh: float) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Strikes K_j on a grid of spacing ``mesh`` over the support and sizes q_j = |x'(K_j)| mesh."""
    n_intervals = 2.0 * config.EXP3_SUPPORT / mesh
    assert abs(n_intervals - round(n_intervals)) < 1e-9, "the mesh must divide the support"
    strikes = -config.EXP3_SUPPORT + mesh * np.arange(round(n_intervals) + 1)
    return strikes, depth_density(strikes) * mesh


def _integrate(values: NDArray[np.float64], dt: float) -> NDArray[np.float64]:
    """Cumulative trapezoid integral on the time grid, starting at zero."""
    return np.concatenate(([0.0], np.cumsum(values[1:] + values[:-1]) * (dt / 2.0)))


def mmrz_lvr(path: NDArray[np.float64], sigma: float, dt: float) -> NDArray[np.float64]:
    """(1/2) int_0^t |x'(X_r)| d<X>_r = (sigma^2/2) int_0^t |x'(X_r)| dr, Proposition 1(a)."""
    return 0.5 * sigma**2 * _integrate(depth_density(path), dt)


def ladder_lvr(
    path: NDArray[np.float64], mesh: float, sigma: float, dt: float, width: float
) -> NDArray[np.float64]:
    """(1/2) sum_j q_j Lambda_t^{K_j} along the path, Proposition 1(c).

    Every level is replenished at its strike, so each strike keeps accumulating its
    local time (sigma^2/w) int 1{|X_r - K_j| < w/2} dr. The band w is narrower than
    the mesh, hence at most one strike is active at each time.
    """
    assert 0 < width < mesh, "the occupation band must be narrower than the ladder mesh"
    strikes, sizes = ladder_strikes(mesh)
    nearest = np.rint((path - strikes[0]) / mesh).astype(np.int64)
    valid = (nearest >= 0) & (nearest < strikes.size)
    index = np.clip(nearest, 0, strikes.size - 1)
    active = valid & (np.abs(path - strikes[index]) < width / 2.0)
    rate = np.where(active, sizes[index], 0.0) / width
    return 0.5 * sigma**2 * _integrate(rate, dt)


def path_errors(
    path: NDArray[np.float64],
    meshes: tuple[float, ...],
    sigma: float,
    dt: float,
    width: float,
    checkpoints: tuple[float, ...] = (0.25, 0.5, 1.0),
) -> list[dict[str, float]]:
    """Errors ladder - MMRZ of one path for every mesh.

    Returns one dict per mesh with keys mesh, mmrz_T, ladder_T, sup_error
    (sup over t of |ladder - MMRZ|) and error_t<fraction> at the checkpoint times.
    """
    reference = mmrz_lvr(path, sigma, dt)
    rows = []
    for mesh in meshes:
        value = ladder_lvr(path, mesh, sigma, dt, width)
        difference = value - reference
        row = {
            "mesh": mesh,
            "mmrz_T": float(reference[-1]),
            "ladder_T": float(value[-1]),
            "sup_error": float(np.max(np.abs(difference))),
        }
        for fraction in checkpoints:
            row[f"error_t{fraction}"] = float(difference[round(fraction * (path.size - 1))])
        rows.append(row)
    return rows


def convergence_order(meshes: NDArray[np.float64], errors: NDArray[np.float64]) -> float:
    """Least-squares slope of log(error) on log(mesh) (numpy.polyfit)."""
    assert np.all(errors > 0)
    return float(np.polyfit(np.log(meshes), np.log(errors), 1)[0])
