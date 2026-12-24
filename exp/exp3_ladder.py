"""Experiment 3: a never re-centred quote ladder converges to the MMRZ LVR (Proposition 1(d))."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from data import generate_synthetic as synthetic
from src import config, ladder, local_time, report
from src.gaussian import psi

DT = config.EXP3_HORIZON / config.EXP3_STEPS
CHECKPOINTS = (0.25, 0.5, 1.0)


def path_of(index: int) -> np.ndarray:
    """Brownian path number ``index`` on the finest grid."""
    return synthetic.brownian_path(
        synthetic.make_rng(3, index), config.EXP3_STEPS, config.EXP3_HORIZON, config.EXP3_SIGMA)


def band_width(dt: float) -> float:
    """Occupation band width: EXP3_BANDWIDTH_STEPS standard deviations of one step."""
    return config.EXP3_BANDWIDTH_STEPS * config.EXP3_SIGMA * np.sqrt(dt)


def errors_of_paths(n_paths: int, stride: int) -> pd.DataFrame:
    """ladder.path_errors for the first ``n_paths`` paths on every ``stride``-th grid point."""
    rows = []
    dt = DT * stride
    for index in range(n_paths):
        for row in ladder.path_errors(path_of(index)[::stride], config.EXP3_MESHES,
                                      config.EXP3_SIGMA, dt, band_width(dt), CHECKPOINTS):
            rows.append({"path": index, **row})
    return pd.DataFrame(rows)


def summarise(errors: pd.DataFrame) -> pd.DataFrame:
    """Cross-path statistics of the errors for every mesh."""
    rows = []
    for mesh, part in errors.groupby("mesh", sort=False):
        row = {
            "mesh": mesh,
            "paths": len(part),
            "mean_mmrz_T": part.mmrz_T.mean(),
            "mean_ladder_T": part.ladder_T.mean(),
            "mean_sup_error": part.sup_error.mean(),
            "median_sup_error": part.sup_error.median(),
            "max_sup_error": part.sup_error.max(),
            "mean_sup_error_over_mesh": part.sup_error.mean() / mesh,
        }
        for fraction in CHECKPOINTS:
            row[f"mean_abs_error_t{fraction}"] = part[f"error_t{fraction}"].abs().mean()
        rows.append(row)
    return pd.DataFrame(rows)


def orders_table(errors: pd.DataFrame) -> pd.DataFrame:
    """Fitted order p of error ~ delta^p, for the cross-path mean and path by path."""
    meshes = np.array(config.EXP3_MESHES)
    columns = ["sup_error"] + [f"error_t{fraction}" for fraction in CHECKPOINTS]
    rows = []
    for column in columns:
        matrix = errors.pivot(index="path", columns="mesh", values=column)[list(meshes)].abs().to_numpy()
        per_path = np.array([ladder.convergence_order(meshes, row) for row in matrix])
        rows.append({
            "error": column,
            "order_of_mean_error": ladder.convergence_order(meshes, matrix.mean(axis=0)),
            "median_path_order": float(np.median(per_path)),
            "min_path_order": float(per_path.min()),
            "share_paths_finest_below_coarsest": float(np.mean(matrix[:, -1] < matrix[:, 0])),
            "share_paths_monotone": float(np.mean(np.all(np.diff(matrix, axis=1) < 0, axis=1))),
        })
    return pd.DataFrame(rows)


def refinement_table() -> pd.DataFrame:
    """Errors for every mesh on coarser and finer time grids of the same paths."""
    parts = []
    for steps in config.EXP3_REFINEMENT_STEPS:
        assert config.EXP3_STEPS % steps == 0
        errors = errors_of_paths(config.EXP3_REFINEMENT_PATHS, config.EXP3_STEPS // steps)
        part = summarise(errors)[["mesh", "paths", "mean_sup_error", "mean_abs_error_t1.0"]]
        part.insert(0, "steps", steps)
        parts.append(part)
    return pd.concat(parts, ignore_index=True)


def two_atom_table() -> pd.DataFrame:
    """The two-atom quote of Proposition 1(b) on the same paths: LVR = (L^{K+} + L^{K-})/2."""
    scale = config.EXP3_SIGMA * np.sqrt(config.EXP3_HORIZON)
    z = np.array([config.EXP3_QUOTE_HALF_SPREAD / scale])
    parts = []
    for index in range(config.EXP3_PATHS):
        increments = np.diff(path_of(index))[None, :] / scale
        parts.append(local_time.two_atom_windows(increments, z, 1, config.EXP3_BANDWIDTH_STEPS)[0, 0])
    half_plus, half_minus, payoff_plus, payoff_minus, ito_plus, ito_minus = scale * np.array(parts).T
    lvr = half_plus + half_minus
    accounting = payoff_plus + payoff_minus - ito_plus + ito_minus
    exact = float(2 * scale * psi(z[0]))
    return pd.DataFrame([{
        "h": config.EXP3_QUOTE_HALF_SPREAD,
        "paths": config.EXP3_PATHS,
        "mean_half_local_times": lvr.mean(),
        "se": lvr.std(ddof=1) / np.sqrt(lvr.size),
        "mean_R_minus_V": accounting.mean(),
        "expected_AS": exact,
        "rmse_local_time_vs_R_minus_V": float(np.sqrt(np.mean((lvr - accounting) ** 2))),
        "correlation": float(np.corrcoef(lvr, accounting)[0, 1]),
    }])


def plot_paths() -> None:
    """Ladder LVR(t) against the MMRZ LVR(t) on the first path."""
    path = path_of(0)
    times = np.linspace(0.0, config.EXP3_HORIZON, path.size)
    reference = ladder.mmrz_lvr(path, config.EXP3_SIGMA, DT)
    figure, axes = plt.subplots(1, 2, figsize=(11, 4))
    axes[0].plot(times[::500], reference[::500], "k", linewidth=2, label="MMRZ")
    for mesh in config.EXP3_MESHES:
        value = ladder.ladder_lvr(path, mesh, config.EXP3_SIGMA, DT, band_width(DT))
        axes[0].plot(times[::500], value[::500], linewidth=1, label=f"ladder, mesh {mesh:g}")
        axes[1].plot(times[::500], (value - reference)[::500], linewidth=1, label=f"mesh {mesh:g}")
    axes[0].set(xlabel="t", ylabel="LVR", title="Ladder and continuous-depth LVR, one path")
    axes[1].set(xlabel="t", ylabel="ladder - MMRZ", title="Error along the path")
    for axis in axes:
        axis.legend(fontsize=8)
    report.save_figure(figure, "exp3_ladder_path")


def plot_errors(summary: pd.DataFrame, refinement: pd.DataFrame) -> None:
    """Uniform error against the mesh, and its dependence on the time grid."""
    figure, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
    for column, label in (("mean_sup_error", "mean"), ("max_sup_error", "max over paths")):
        axes[0].loglog(summary.mesh, summary[column], "o-", label=label)
    axes[0].loglog(summary.mesh, summary.mean_sup_error.iloc[0] * summary.mesh / summary.mesh.iloc[0],
                   "k--", label="O(mesh)")
    axes[0].set(xlabel="mesh", ylabel="sup over t of |ladder - MMRZ|",
                title=f"{config.EXP3_PATHS} paths, {config.EXP3_STEPS:,} steps")
    for steps, part in refinement.groupby("steps"):
        axes[1].loglog(part.mesh, part.mean_sup_error, "o-", label=f"{steps:,} steps")
    axes[1].set(xlabel="mesh", title="Time-grid refinement (mean sup error)")
    for axis in axes:
        axis.set_xticks(config.EXP3_MESHES, [f"{mesh:g}" for mesh in config.EXP3_MESHES])
        axis.tick_params(axis="x", which="minor", bottom=False, labelbottom=False)
        axis.legend()
    report.save_figure(figure, "exp3_convergence")


def main() -> None:
    """Run the mesh study, the time-grid study and the two-atom case."""
    errors = errors_of_paths(config.EXP3_PATHS, 1)
    summary = summarise(errors)
    refinement = refinement_table()
    orders = orders_table(errors)
    two_atom = two_atom_table()
    report.save_table(summary, "exp3_mesh_errors")
    report.save_table(orders, "exp3_convergence_orders")
    report.save_table(refinement, "exp3_grid_refinement")
    report.save_table(two_atom, "exp3_two_atom")
    plot_paths()
    plot_errors(summary, refinement)
    for table in (summary, orders, refinement, two_atom):
        print(table.to_string(index=False))


if __name__ == "__main__":
    main()
