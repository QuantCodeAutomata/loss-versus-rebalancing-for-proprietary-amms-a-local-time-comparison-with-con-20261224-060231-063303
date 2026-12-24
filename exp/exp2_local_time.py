"""Experiment 2: local-time representation of the LVR of a two-atom quote (Proposition 1(b), Step 10).

Windows are simulated on [0,1] and scaled by a = sigma sqrt(L), so one set of paths
serves every (asset, L, h) through the standardised strike distance z = h/a.
"""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from data import generate_synthetic as synthetic
from src import config, local_time, quote, report
from src.gaussian import psi

HISTOGRAM_Z = config.EXP2_PLOT_HALF_SPREAD / (quote.asset_sigma("ETH") * np.sqrt(config.EXP2_PLOT_LAG))


def parameter_grid() -> pd.DataFrame:
    """All (asset, L, h) cells with a = sigma sqrt(L) and z = h/a."""
    rows = []
    for asset in config.ASSETS:
        sigma = quote.asset_sigma(asset)
        for lag in config.EXP2_LAGS:
            for h in config.EXP2_HALF_SPREADS:
                a = sigma * np.sqrt(lag)
                rows.append({"asset": asset, "lag_s": lag, "h_bps": h, "a_bps": a, "z": h / a})
    return pd.DataFrame(rows)


def simulate(z_levels: np.ndarray, n_windows: int) -> dict[int, np.ndarray]:
    """Per-window statistics on every grid: {steps: array (windows, levels, statistics)}."""
    grids = (*config.EXP2_REFINEMENT_STEPS, config.EXP2_STEPS)
    assert all(config.EXP2_STEPS % steps == 0 for steps in grids)
    results = {steps: [] for steps in grids}
    for chunk, start in enumerate(range(0, n_windows, config.EXP2_CHUNK_WINDOWS)):
        size = min(config.EXP2_CHUNK_WINDOWS, n_windows - start)
        increments = synthetic.brownian_increments(
            synthetic.make_rng(2, chunk), size, config.EXP2_STEPS)
        for steps in grids:
            results[steps].append(local_time.two_atom_windows(
                increments, z_levels, config.EXP2_STEPS // steps, config.EXP2_BANDWIDTH_STEPS))
    return {steps: np.concatenate(parts) for steps, parts in results.items()}


def window_values(statistics: np.ndarray) -> dict[str, np.ndarray]:
    """Per-window quantities in units of a from the columns of local_time.STATISTICS."""
    half_plus, half_minus, payoff_plus, payoff_minus, ito_plus, ito_minus = statistics.T
    return {
        "local_time": half_plus + half_minus,
        "strangle": payoff_plus + payoff_minus,
        "accounting": payoff_plus + payoff_minus - ito_plus + ito_minus,
        "half_lt_plus": half_plus,
        "payoff_plus": payoff_plus,
        "tanaka_plus": payoff_plus - ito_plus,
    }


def mean_and_se(sample: np.ndarray) -> tuple[float, float]:
    """Sample mean and its standard error."""
    return float(sample.mean()), float(sample.std(ddof=1) / np.sqrt(sample.size))


def expectation_table(grid: pd.DataFrame, statistics: np.ndarray, columns: np.ndarray) -> pd.DataFrame:
    """Means of the local-time, strangle and accounting LVR against AS(L,h) (equation (10))."""
    rows = []
    for cell, column in zip(grid.to_dict("records"), columns):
        a = cell["a_bps"]
        values = window_values(statistics[:, column])
        exact = 2 * a * float(psi(cell["z"]))
        row = {**cell, "AS_closed_bps": exact}
        for name in ("local_time", "strangle", "accounting"):
            mean, se = mean_and_se(a * values[name])
            row |= {f"{name}_mean_bps": mean, f"{name}_se_bps": se,
                    f"{name}_rel_error": mean / exact - 1, f"{name}_z_score": (mean - exact) / se}
        half_mean, half_se = mean_and_se(a * values["half_lt_plus"])
        row |= {"half_lt_plus_mean_bps": half_mean, "half_lt_plus_se_bps": half_se,
                "a_psi_bps": a * float(psi(cell["z"]))}
        rows.append(row)
    return pd.DataFrame(rows)


def pathwise_table(grid: pd.DataFrame, statistics: np.ndarray, columns: np.ndarray) -> pd.DataFrame:
    """Variances of (1/2) Lambda^{K+}, of (X_u-K+)^+ and of the Tanaka side, and pathwise gaps."""
    rows = []
    for cell, column in zip(grid.to_dict("records"), columns):
        a = cell["a_bps"]
        values = {name: a * value for name, value in window_values(statistics[:, column]).items()}
        var_lt, var_payoff = (a**2 * v for v in local_time.two_atom_variances(cell["z"]))
        rows.append({
            **cell,
            "var_half_lt_plus": values["half_lt_plus"].var(ddof=1),
            "var_half_lt_plus_exact": var_lt,
            "var_payoff_plus": values["payoff_plus"].var(ddof=1),
            "var_payoff_plus_exact": var_payoff,
            "var_tanaka_plus": values["tanaka_plus"].var(ddof=1),
            "rmse_half_lt_vs_tanaka_bps": rmse(values["half_lt_plus"], values["tanaka_plus"]),
            "rmse_half_lt_vs_payoff_bps": rmse(values["half_lt_plus"], values["payoff_plus"]),
            "rmse_lvr_vs_accounting_bps": rmse(values["local_time"], values["accounting"]),
            "rmse_lvr_vs_strangle_bps": rmse(values["local_time"], values["strangle"]),
        })
    return pd.DataFrame(rows)


def rmse(first: np.ndarray, second: np.ndarray) -> float:
    """Root mean squared difference."""
    return float(np.sqrt(np.mean((first - second) ** 2)))


def convergence_table(z_levels: np.ndarray, results: dict[int, np.ndarray]) -> pd.DataFrame:
    """Bias and pathwise error of the local-time estimate, in units of a, for every grid."""
    rows = []
    for steps, statistics in results.items():
        for column, z in enumerate(z_levels):
            values = window_values(statistics[:, column])
            exact = 2 * float(psi(z))
            mean, se = mean_and_se(values["local_time"])
            rows.append({
                "steps": steps, "z": z, "mean_over_a": mean, "exact_over_a": exact,
                "bias_over_a": mean - exact, "se_over_a": se,
                "rmse_vs_accounting_over_a": rmse(values["local_time"], values["accounting"]),
            })
    return pd.DataFrame(rows)


def plot_convergence(table: pd.DataFrame) -> None:
    """Pathwise error and bias of the estimator against the number of steps."""
    figure, axes = plt.subplots(1, 2, figsize=(11, 4))
    z_values = np.sort(table.z.unique())
    for z in z_values[np.linspace(0, z_values.size - 1, 5).astype(int)]:
        part = table[table.z == z]
        axes[0].loglog(part.steps, part.rmse_vs_accounting_over_a, "o-", label=f"z = {z:.3g}")
        axes[1].semilogx(part.steps, part.bias_over_a, "o-", label=f"z = {z:.3g}")
    reference = np.sort(table.steps.unique()).astype(float)
    axes[0].loglog(reference, reference**-0.25 / 2, "k--", label="n^(-1/4)")
    axes[0].set(xlabel="time steps per window", ylabel="RMSE / a", title="Local time vs R - V(X), by path")
    axes[1].set(xlabel="time steps per window", ylabel="bias / a", title="Bias of the mean LVR")
    axes[1].axhline(0.0, color="grey", linewidth=0.8)
    for axis in axes:
        axis.legend()
    report.save_figure(figure, "exp2_convergence")


def plot_pathwise(statistics: np.ndarray) -> None:
    """Half local time against the Tanaka side and against the one-shot payoff, by window."""
    values = window_values(statistics)
    sample = slice(0, 5000)
    figure, axes = plt.subplots(1, 2, figsize=(10, 4.5), sharex=True, sharey=True)
    for axis, name, title in zip(
        axes, ("tanaka_plus", "payoff_plus"),
        ("(X-K)+ - stochastic integral (Tanaka)", "one-shot payoff (X-K)+ (Step 10)"),
    ):
        axis.scatter(values["half_lt_plus"][sample], values[name][sample], s=3, alpha=0.3)
        limit = float(values["half_lt_plus"][sample].max())
        axis.plot([0, limit], [0, limit], "k--", linewidth=0.8, label="equality")
        axis.set(xlabel="half local time / a", title=title)
        axis.legend()
    axes[0].set_ylabel("value / a")
    figure.suptitle(
        f"ETH, L = {config.EXP2_PLOT_LAG} s, h = {config.EXP2_PLOT_HALF_SPREAD} bps (z = {HISTOGRAM_Z:.3f})"
    )
    report.save_figure(figure, "exp2_pathwise")


def main() -> None:
    """Simulate the windows and save expectation, pathwise and convergence tables."""
    grid = parameter_grid()
    z_levels, columns = np.unique(grid.z.to_numpy(), return_inverse=True)
    results = simulate(z_levels, config.EXP2_WINDOWS)
    finest = results[config.EXP2_STEPS]
    expectation = expectation_table(grid, finest, columns)
    report.save_table(expectation, "exp2_expectation")
    report.save_table(pathwise_table(grid, finest, columns), "exp2_pathwise")
    convergence = convergence_table(z_levels, results)
    report.save_table(convergence, "exp2_convergence")
    plot_convergence(convergence)
    plot_pathwise(finest[:, int(np.argmin(np.abs(z_levels - HISTOGRAM_Z)))])
    print(expectation[["asset", "lag_s", "h_bps", "AS_closed_bps", "local_time_mean_bps",
                       "strangle_mean_bps", "local_time_z_score", "strangle_z_score"]].to_string(index=False))


if __name__ == "__main__":
    main()
