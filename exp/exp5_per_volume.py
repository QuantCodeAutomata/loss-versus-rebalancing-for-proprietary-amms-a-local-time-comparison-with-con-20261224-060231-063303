"""Experiment 5: informed profit per unit of volume, PropAMM against CFMM (Proposition 5, Table 3)."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from data import generate_synthetic as synthetic
from src import cfmm, config, paper_values, quote, report
from src.gaussian import phi

DECIMALS = 3


def cfmm_per_volume(sigma: float, block: float) -> tuple[float, float]:
    """Arbitrageur profit net of fee per unit of arbitrage volume: (g = 0, xi << 1)."""
    s = sigma * np.sqrt(block)
    return float(s * np.sqrt(np.pi / 8)), float(cfmm.BETA * s)


def table3_comparison() -> pd.DataFrame:
    """Every cell of Table 3 from the formulas, next to the printed value."""
    rows = []
    for asset, lag, a_paper, zero_fee, small_xi, *propamm in paper_values.TABLE3:
        sigma = quote.asset_sigma(asset)
        cells = [("a", sigma * np.sqrt(lag), a_paper)]
        computed_zero, computed_small = cfmm_per_volume(sigma, lag)
        cells += [("CFMM g=0", computed_zero, zero_fee), ("CFMM xi<<1", computed_small, small_xi)]
        cells += [(f"PropAMM h={h}", float(quote.profit_per_informed_volume(sigma, lag, h)), printed)
                  for h, printed in zip(config.TABLE3_HALF_SPREADS, propamm)]
        rows += [report.comparison_row({"asset": asset, "lag_s": lag, "quantity": name},
                                       value, printed, DECIMALS) for name, value, printed in cells]
    return pd.DataFrame(rows)


def section52_values() -> pd.DataFrame:
    """SOL, h = 0.6 bps: AS per arrival and per unit of informed volume (Section 5.2)."""
    sigma = quote.asset_sigma("SOL")
    h = config.SECTION52_HALF_SPREAD
    rows = []
    for lag, per_arrival, per_volume in zip(
        config.SECTION52_LAGS, paper_values.SECTION52_PER_ARRIVAL, paper_values.SECTION52_PER_VOLUME
    ):
        rows.append(report.comparison_row(
            {"quantity": "AS per arrival", "lag_s": lag},
            float(quote.adverse_selection(sigma, lag, h)), per_arrival, DECIMALS))
        rows.append(report.comparison_row(
            {"quantity": "PropAMM per volume", "lag_s": lag},
            float(quote.profit_per_informed_volume(sigma, lag, h)), per_volume, DECIMALS))
    for block, printed in zip(config.SECTION52_BLOCKS, paper_values.SECTION52_CFMM_RANGE):
        low, high = sorted(cfmm_per_volume(sigma, block))
        for label, value, target in (("CFMM per volume, xi<<1", low, printed[0]),
                                     ("CFMM per volume, g=0", high, printed[1])):
            rows.append(report.comparison_row(
                {"quantity": label, "lag_s": block}, value, target, 2))
    factor = float(quote.adverse_selection(sigma, 0.4, h) / quote.adverse_selection(sigma, 0.05, h))
    rows.append(report.comparison_row(
        {"quantity": "AS per arrival, L=0.4 over L=0.05", "lag_s": np.nan},
        factor, paper_values.SECTION52_ARRIVAL_FACTOR, 0))
    return pd.DataFrame(rows)


def section52_ratios() -> pd.DataFrame:
    """CFMM / PropAMM per-volume ratios of Section 5.2 (range over g = 0 and xi << 1)."""
    sigma = quote.asset_sigma("SOL")
    rows = []
    for block, lag, *printed in paper_values.SECTION52_RATIOS:
        propamm = float(quote.profit_per_informed_volume(sigma, lag, config.SECTION52_HALF_SPREAD))
        computed = sorted(value / propamm for value in cfmm_per_volume(sigma, block))
        decimals = 2 if printed[1] < 2 else 1
        for bound, value, target in zip(("low", "high"), computed, printed):
            rows.append(report.comparison_row(
                {"cfmm_block_s": block, "propamm_lag_s": lag, "bound": bound}, value, target, decimals))
    return pd.DataFrame(rows)


def asymptotics() -> pd.DataFrame:
    """m(L,0) against 2 phi(0) a and m(L,h) h / a^2 as z grows (Proposition 5(a))."""
    rows = []
    for asset in config.ASSETS:
        sigma = quote.asset_sigma(asset)
        for lag in config.TABLE3_LAGS:
            a = sigma * np.sqrt(lag)
            at_zero = float(quote.profit_per_informed_volume(sigma, lag, 0.0))
            rows.append({"asset": asset, "lag_s": lag, "z": 0.0, "m_over_reference": at_zero / (2 * phi(0.0) * a),
                         "m_over_a": at_zero / a, "relative_gap_times_z2": np.nan})
            for z in config.EXP5_ASYMPTOTIC_Z:
                value = float(quote.profit_per_informed_volume(sigma, lag, z * a))
                ratio = value / (a / z)
                rows.append({"asset": asset, "lag_s": lag, "z": z, "m_over_reference": ratio,
                             "m_over_a": value / a, "relative_gap_times_z2": (ratio - 1) * z**2})
    return pd.DataFrame(rows)


def monte_carlo() -> pd.DataFrame:
    """m(L,h) as the conditional mean E[D - h | D > h] with D ~ N(0, a^2)."""
    rows = []
    for asset_index, asset in enumerate(config.ASSETS):
        sigma = quote.asset_sigma(asset)
        for lag_index, lag in enumerate(config.TABLE3_LAGS):
            rng = synthetic.make_rng(5, asset_index, lag_index)
            draws = sigma * np.sqrt(lag) * synthetic.standard_normals(rng, config.EXP5_MC_DRAWS)
            for h in config.TABLE3_HALF_SPREADS:
                gains = draws[draws > h] - h
                exact = float(quote.profit_per_informed_volume(sigma, lag, h))
                se = gains.std(ddof=1) / np.sqrt(gains.size)
                rows.append({"asset": asset, "lag_s": lag, "h_bps": h, "trades": gains.size,
                             "mc_mean_bps": gains.mean(), "mc_se_bps": se, "formula_bps": exact,
                             "z_score": (gains.mean() - exact) / se})
    return pd.DataFrame(rows)


def plot_per_volume() -> None:
    """m(L,h) against the lag with the CFMM band at equal block length."""
    lags = np.logspace(np.log10(0.05), np.log10(12), 200)
    figure, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
    for axis, asset in zip(axes, config.ASSETS):
        sigma = quote.asset_sigma(asset)
        for h in (*config.TABLE3_HALF_SPREADS, config.SECTION52_HALF_SPREAD):
            axis.plot(lags, quote.profit_per_informed_volume(sigma, lags, h), label=f"PropAMM h = {h} bps")
        s = sigma * np.sqrt(lags)
        axis.fill_between(lags, cfmm.BETA * s, np.sqrt(np.pi / 8) * s, color="grey", alpha=0.4,
                          label="CFMM (xi << 1 to g = 0)")
        axis.set(xscale="log", yscale="log", xlabel="lag = block length (s)", title=asset)
        axis.legend(fontsize=8)
    axes[0].set_ylabel("profit per unit of volume (bps)")
    report.save_figure(figure, "exp5_per_volume")


def main() -> None:
    """Reproduce Table 3 and the Section 5.2 comparisons and check the asymptotics."""
    tables = {
        "exp5_table3_comparison": table3_comparison(),
        "exp5_section52_values": section52_values(),
        "exp5_section52_ratios": section52_ratios(),
        "exp5_asymptotics": asymptotics(),
        "exp5_monte_carlo": monte_carlo(),
    }
    for name, table in tables.items():
        report.save_table(table, name)
    plot_per_volume()
    table3 = tables["exp5_table3_comparison"]
    print(f"Table 3 cells matching the printed rounding: {int(table3.rounds_to_paper.sum())}/{len(table3)}")
    print(table3[~table3.rounds_to_paper].to_string(index=False))
    print(tables["exp5_section52_values"].to_string(index=False))
    print(tables["exp5_section52_ratios"].to_string(index=False))
    print(tables["exp5_asymptotics"].head(5).to_string(index=False))
    print("max |z| Monte Carlo:", tables["exp5_monte_carlo"].z_score.abs().max())


if __name__ == "__main__":
    main()
