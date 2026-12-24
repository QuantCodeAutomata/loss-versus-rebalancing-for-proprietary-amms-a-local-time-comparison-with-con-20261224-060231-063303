"""Experiment 4: LVR split between fees and arbitrage with blocks (Section 3.1, Table 4, Appendix B)."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from data import generate_synthetic as synthetic
from src import cfmm, config, paper_values, quote, report

SHARE_DECIMALS = 1


def simulate_chains(rng: np.random.Generator, s: float, g: float) -> dict[str, np.ndarray]:
    """Per-chain sums over the measured blocks of chains with block volatility s and band g.

    The chains start uniformly on the band and run EXP4_BURN_IN_BLOCKS discarded blocks.
    """
    chi = synthetic.uniform_mispricing(rng, g, config.EXP4_CHAINS)
    totals = np.zeros((config.EXP4_CHAINS, 5))
    start = chi.copy()
    for phase_blocks, measured in ((config.EXP4_BURN_IN_BLOCKS, False),
                                   (config.EXP4_BLOCKS_PER_CHAIN, True)):
        if measured:
            start = chi.copy()
        for first in range(0, phase_blocks, config.EXP4_CHUNK_BLOCKS):
            size = min(config.EXP4_CHUNK_BLOCKS, phase_blocks - first)
            returns = s * synthetic.standard_normals(rng, (config.EXP4_CHAINS, size))
            sums = cfmm.run_blocks(chi, returns, g)
            if measured:
                totals += sums
    names = ("sum_d", "sum_d2", "sum_r2", "count", "cross")
    result = dict(zip(names, totals.T))
    result["start"], result["end"] = start, chi.copy()
    return result


def table4_formula() -> pd.DataFrame:
    """Every cell of Table 4 from equation (4), next to the printed value."""
    rows = []
    for asset, block, *shares in paper_values.TABLE4:
        sigma = quote.asset_sigma(asset)
        for fee, printed in zip(config.TABLE4_FEES_BPS, shares):
            xi = sigma * np.sqrt(block) / cfmm.fee_band(fee)
            label = {"asset": asset, "block_s": block, "fee_bps": fee, "xi": xi,
                     "outside_regime": bool(xi > 1)}
            value = 100 * cfmm.arbitrageur_share(sigma, block, fee)
            rows.append(report.comparison_row(label, value, printed, SHARE_DECIMALS))
    return pd.DataFrame(rows)


def cell_statistics(asset: str, block: float, fee: float, sums: dict[str, np.ndarray]) -> dict:
    """Arbitrageur share, total LVR rate and the accounting identity of one simulated cell."""
    sigma = quote.asset_sigma(asset)
    g = cfmm.fee_band(fee)
    fees, arbitrage = cfmm.split_of_lvr(sums["sum_d"], sums["sum_d2"], g)
    total = fees + arbitrage
    horizon = config.EXP4_BLOCKS_PER_CHAIN * block
    theory_rate = sigma**2 / 8.0
    # sum(2 g d + d^2) = QV + 2 sum(chi r) + chi_0^2 - chi_T^2, exact for the block recursion.
    identity = (sums["sum_r2"] + 2 * sums["cross"] + sums["start"] ** 2 - sums["end"] ** 2) / 8.0
    share = arbitrage.sum() / total.sum()
    ratio = cfmm.overshoot_ratio(sums["sum_d"].sum(), sums["sum_d2"].sum())
    return {
        "xi": sigma * np.sqrt(block) / g,
        "simulated_share_pct": 100 * share,
        "share_se_pct": 100 * cfmm.ratio_standard_error(arbitrage, total),
        "formula_share_pct": 100 * cfmm.arbitrageur_share(sigma, block, fee),
        "total_lvr_rate": total.sum() / (config.EXP4_CHAINS * horizon),
        "theory_rate_sigma2_over_8": theory_rate,
        "total_over_theory": total.sum() / (config.EXP4_CHAINS * horizon) / theory_rate,
        "total_over_theory_se": float(total.std(ddof=1) / np.sqrt(total.size) / (theory_rate * horizon)),
        "total_over_qv8": total.sum() / (sums["sum_r2"].sum() / 8.0),
        "identity_max_rel_gap": float(np.max(np.abs(total - identity)) / total.mean()),
        "kappa_simulated": ratio / g,
        "overshoot_ratio_over_s": ratio / (sigma * np.sqrt(block)),
        "arbitrages_per_block": sums["count"].sum() / (config.EXP4_CHAINS * config.EXP4_BLOCKS_PER_CHAIN),
    }


def simulate_table4() -> pd.DataFrame:
    """Simulate every (asset, block, fee) cell and compare the share with Table 4."""
    rows = []
    for asset_index, (asset, block, *shares) in enumerate(paper_values.TABLE4):
        s = quote.asset_sigma(asset) * np.sqrt(block)
        for fee_index, (fee, printed) in enumerate(zip(config.TABLE4_FEES_BPS, shares)):
            sums = simulate_chains(synthetic.make_rng(4, asset_index, fee_index), s, cfmm.fee_band(fee))
            stats = cell_statistics(asset, block, fee, sums)
            row = report.comparison_row(
                {"asset": asset, "block_s": block, "fee_bps": fee, "outside_regime": bool(stats["xi"] > 1)},
                stats["simulated_share_pct"], printed, SHARE_DECIMALS)
            rows.append({**row, **stats})
    return pd.DataFrame(rows)


def overshoot_study() -> pd.DataFrame:
    """E[d^2]/(2 E[d]) in units of s against xi = s/g; xi = 0 in the grid encodes g = 0."""
    rows = []
    for index, xi in enumerate(config.EXP4_XI_GRID):
        g = 0.0 if xi == 0 else 1.0 / xi
        sums = simulate_chains(synthetic.make_rng(4, 100, index), 1.0, g)
        ratio = cfmm.overshoot_ratio(sums["sum_d"].sum(), sums["sum_d2"].sum())
        se = cfmm.ratio_standard_error(sums["sum_d2"], 2 * sums["sum_d"])
        rows.append({
            "regime": "g = 0" if xi == 0 else "xi = s/g",
            "xi": np.inf if xi == 0 else xi,
            "ratio_over_s": ratio,
            "se_over_s": se,
            "quadrature_over_s": cfmm.stationary_overshoot_ratio(g, config.EXP4_QUADRATURE_NODES),
            "beta": cfmm.BETA,
            "sqrt_pi_over_8": np.sqrt(np.pi / 8),
            "rel_to_beta": ratio / cfmm.BETA - 1,
            "rel_to_sqrt_pi_over_8": ratio / np.sqrt(np.pi / 8) - 1,
            "arbitrages": int(sums["count"].sum()),
        })
    return pd.DataFrame(rows)


def plot_shares(table: pd.DataFrame) -> None:
    """Simulated shares against equation (4) over a continuum of block lengths."""
    blocks = np.logspace(np.log10(0.2), np.log10(13), 100)
    figure, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
    for axis, asset in zip(axes, config.ASSETS):
        sigma = quote.asset_sigma(asset)
        for fee in config.TABLE4_FEES_BPS:
            curve = [100 * cfmm.arbitrageur_share(sigma, block, fee) for block in blocks]
            line, = axis.plot(blocks, curve, label=f"equation (4), fee {fee:g} bps")
            part = table[(table.asset == asset) & (table.fee_bps == fee)]
            for outside, marker, face in ((False, "o", line.get_color()), (True, "o", "none")):
                cells = part[part.outside_regime == outside]
                axis.plot(cells.block_s, cells.simulated_share_pct, marker, markerfacecolor=face,
                          markeredgecolor=line.get_color(), linestyle="none")
        axis.plot([], [], "ko", linestyle="none", label="simulation (hollow: xi > 1)")
        axis.set(xscale="log", xlabel="block length (s)", title=asset)
        axis.legend(fontsize=8)
    axes[0].set_ylabel("arbitrageur share of LVR (%)")
    report.save_figure(figure, "exp4_shares")


def plot_overshoot(study: pd.DataFrame) -> None:
    """Overshoot ratio against xi with the two limits."""
    finite = study[np.isfinite(study.xi)]
    zero_band = study[~np.isfinite(study.xi)].ratio_over_s.iloc[0]
    figure, axis = plt.subplots(figsize=(7, 4))
    axis.errorbar(finite.xi, finite.ratio_over_s, yerr=2 * finite.se_over_s, fmt="o-", label="simulation")
    axis.axhline(zero_band, color="C1", linestyle=":", label="simulation, g = 0")
    axis.axhline(cfmm.BETA, color="k", linestyle="--", label="beta = -zeta(1/2)/sqrt(2 pi)")
    axis.axhline(np.sqrt(np.pi / 8), color="grey", linestyle="-.", label="sqrt(pi/8)")
    axis.set(xscale="log", xlabel="xi = s/g", ylabel="E[d^2] / (2 E[d] s)", title="Overshoot law")
    axis.legend()
    report.save_figure(figure, "exp4_overshoot")


def main() -> None:
    """Reproduce Table 4, simulate the block dynamics and the overshoot law."""
    formula = table4_formula()
    report.save_table(formula, "exp4_table4_formula")
    simulated = simulate_table4()
    report.save_table(simulated, "exp4_table4_simulation")
    study = overshoot_study()
    report.save_table(study, "exp4_overshoot")
    plot_shares(simulated)
    plot_overshoot(study)
    print(f"formula cells matching the printed rounding: {int(formula.rounds_to_paper.sum())}/{len(formula)}")
    print(formula[~formula.rounds_to_paper].to_string(index=False))
    print(simulated[["asset", "block_s", "fee_bps", "xi", "simulated_share_pct", "share_se_pct",
                     "formula_share_pct", "paper", "verdict", "total_over_theory",
                     "total_over_theory_se", "identity_max_rel_gap"]].to_string(index=False))
    print(study.to_string(index=False))


if __name__ == "__main__":
    main()
