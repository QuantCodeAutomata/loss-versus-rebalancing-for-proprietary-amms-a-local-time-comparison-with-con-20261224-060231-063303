"""Experiment 1: expected LVR of a two-sided quote, AS(L,h) (Lemma 1, Proposition 2, Table 1)."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from data import generate_synthetic as synthetic
from src import config, paper_values, quote, report
from src.gaussian import gaussian_call, phi, phi_bar, psi

TABLE1_DECIMALS = 3
MC_CHUNK = 2_000_000


def table1_comparison() -> pd.DataFrame:
    """Every cell of Table 1 computed from the annual volatility, next to the printed value."""
    rows = []
    for asset, lag, a_paper, *values, probability in paper_values.TABLE1:
        sigma = quote.asset_sigma(asset)
        label = {"asset": asset, "lag_s": lag}
        a = sigma * np.sqrt(lag)
        rows.append(report.comparison_row({**label, "quantity": "a"}, a, a_paper, TABLE1_DECIMALS))
        for h, printed in zip(config.TABLE1_HALF_SPREADS, values):
            computed = float(quote.adverse_selection(sigma, lag, h))
            rows.append(report.comparison_row(
                {**label, "quantity": f"AS(h={h})"}, computed, printed, TABLE1_DECIMALS))
        computed = float(quote.trade_probability(sigma, lag, config.TABLE1_PROBABILITY_HALF_SPREAD))
        rows.append(report.comparison_row(
            {**label, "quantity": f"P(h={config.TABLE1_PROBABILITY_HALF_SPREAD})"},
            computed, probability, TABLE1_DECIMALS))
    return pd.DataFrame(rows)


def volatility_conventions() -> pd.DataFrame:
    """Column a of Table 1 under a 365-day and a 252-day year of 24-hour days."""
    printed = {(row[0], row[1]): row[2] for row in paper_values.TABLE1}
    rows = []
    for days in (365, 252):
        for asset, annual in zip(config.ASSETS, (config.ANNUAL_VOL_ETH, config.ANNUAL_VOL_SOL)):
            sigma = annual * config.BPS_PER_UNIT / np.sqrt(days * 24 * 3600)
            errors = [abs(sigma * np.sqrt(lag) - printed[asset, lag]) for lag in config.TABLE1_LAGS]
            matches = [report.matches_rounding(sigma * np.sqrt(lag), printed[asset, lag], 3)
                       for lag in config.TABLE1_LAGS]
            rows.append({"days_per_year": days, "asset": asset, "sigma_bps_per_sqrt_s": sigma,
                         "max_abs_error_a_bps": max(errors), "cells_matching": sum(matches),
                         "cells": len(matches)})
    return pd.DataFrame(rows)


def lemma1_checks() -> pd.DataFrame:
    """Finite-difference and limit checks of the properties of psi stated in Lemma 1."""
    step = config.EXP1_FD_STEP
    z = np.linspace(0.0, 6.0, 601)
    first = (psi(z + step) - psi(z - step)) / (2 * step)
    wide = step ** 0.5 / 10
    second = (psi(z + wide) - 2 * psi(z) + psi(z - wide)) / wide**2
    a, h = np.meshgrid(np.linspace(0.2, 4.0, 77), np.linspace(0.0, 2.0, 41))
    d_da = (gaussian_call(h, a + step) - gaussian_call(h, a - step)) / (2 * step)
    rows = [
        ("max |psi' + Phi_bar|", float(np.max(np.abs(first + phi_bar(z))))),
        ("max |psi'' - phi|", float(np.max(np.abs(second - phi(z))))),
        ("max |d/da [a psi(h/a)] - phi(h/a)|", float(np.max(np.abs(d_da - phi(h / a))))),
        ("|psi(0) - 1/sqrt(2 pi)|", float(abs(psi(0.0) - 1 / np.sqrt(2 * np.pi)))),
        ("|phi(0) - 1/sqrt(2 pi)|", float(abs(phi(0.0) - 1 / np.sqrt(2 * np.pi)))),
    ]
    for point in config.EXP1_MILLS_POINTS:
        ratio = float(psi(point) * point**2 / phi(point))
        rows.append((f"psi(z) z^2 / phi(z) at z={point:g}", ratio))
        rows.append((f"(ratio - 1) z^2 at z={point:g}", (ratio - 1) * point**2))
    return pd.DataFrame(rows, columns=["check", "value"])


def proposition2_checks() -> pd.DataFrame:
    """Proposition 2(i), (ii) and (iv) on the Table 1 grid."""
    errors = {"(i) AS(L,0) - sigma sqrt(2L/pi)": 0.0, "(ii) dAS/dL": 0.0, "(ii) dAS/dh": 0.0,
              "(ii) dAS/dsigma": 0.0, "(iv) probability - 2 Phi_bar(z)": 0.0}
    for asset in config.ASSETS:
        sigma = quote.asset_sigma(asset)
        for lag in config.TABLE1_LAGS:
            at_zero = float(quote.adverse_selection(sigma, lag, 0.0))
            errors["(i) AS(L,0) - sigma sqrt(2L/pi)"] = max(
                errors["(i) AS(L,0) - sigma sqrt(2L/pi)"], abs(at_zero - sigma * np.sqrt(2 * lag / np.pi)))
            for h in config.TABLE1_HALF_SPREADS:
                analytic = quote.adverse_selection_derivatives(sigma, lag, h)
                for name, value, numeric in zip(
                    ("(ii) dAS/dL", "(ii) dAS/dh", "(ii) dAS/dsigma"), analytic,
                    finite_differences(sigma, lag, h),
                ):
                    errors[name] = max(errors[name], abs(value - numeric))
                z = h / (sigma * np.sqrt(lag))
                gap = abs(float(quote.trade_probability(sigma, lag, h)) - 2 * float(phi_bar(z)))
                errors["(iv) probability - 2 Phi_bar(z)"] = max(errors["(iv) probability - 2 Phi_bar(z)"], gap)
    return pd.DataFrame({"property": list(errors), "max_abs_difference": list(errors.values())})


def finite_differences(sigma: float, lag: float, h: float) -> tuple[float, float, float]:
    """Central differences of AS in L, h and sigma; h = 0 uses the symmetric extension of psi."""
    step_l = config.EXP1_FD_STEP * lag
    step_h = config.EXP1_FD_STEP
    step_s = config.EXP1_FD_STEP * sigma

    def value(s: float, lag_: float, h_: float) -> float:
        a = s * np.sqrt(lag_)
        return float(2 * a * psi(h_ / a))

    return (
        (value(sigma, lag + step_l, h) - value(sigma, lag - step_l, h)) / (2 * step_l),
        (value(sigma, lag, h + step_h) - value(sigma, lag, h - step_h)) / (2 * step_h),
        (value(sigma + step_s, lag, h) - value(sigma - step_s, lag, h)) / (2 * step_s),
    )


def small_lag_limit() -> pd.DataFrame:
    """Proposition 2(iii): AS against 2 a^3 h^-2 phi(h/a) and against powers of L as L -> 0."""
    h = config.EXP1_SMALL_LAG_HALF_SPREAD
    rows = []
    for asset in config.ASSETS:
        sigma = quote.asset_sigma(asset)
        for lag in config.EXP1_SMALL_LAGS:
            value = float(quote.adverse_selection(sigma, lag, h))
            leading = float(quote.adverse_selection_small_lag(sigma, lag, h))
            rows.append({"asset": asset, "h_bps": h, "lag_s": lag, "AS_bps": value,
                         "leading_term_bps": leading, "ratio": value / leading,
                         "AS_over_L": value / lag, "AS_over_L4": value / lag**4})
    return pd.DataFrame(rows)


def monte_carlo_strangle() -> pd.DataFrame:
    """E[(D-h)^+ + (-D-h)^+] and P(|D| > h) with D = sigma sqrt(L) Z, against the closed forms."""
    rows = []
    half_spreads = np.array(config.TABLE1_HALF_SPREADS)
    for asset_index, asset in enumerate(config.ASSETS):
        sigma = quote.asset_sigma(asset)
        for lag_index, lag in enumerate(config.TABLE1_LAGS):
            rng = synthetic.make_rng(1, asset_index, lag_index)
            sums = np.zeros((3, half_spreads.size))
            remaining = config.EXP1_MC_DRAWS
            while remaining > 0:
                size = min(MC_CHUNK, remaining)
                magnitude = np.abs(sigma * np.sqrt(lag) * synthetic.standard_normals(rng, size))
                for j, h in enumerate(half_spreads):
                    payoff = np.maximum(magnitude - h, 0.0)
                    sums[:, j] += payoff.sum(), (payoff**2).sum(), np.count_nonzero(magnitude > h)
                remaining -= size
            n = config.EXP1_MC_DRAWS
            for j, h in enumerate(half_spreads):
                mean = sums[0, j] / n
                se = np.sqrt(max(sums[1, j] / n - mean**2, 0.0) / n)
                exact = float(quote.adverse_selection(sigma, lag, h))
                rows.append({
                    "asset": asset, "lag_s": lag, "h_bps": h, "mc_mean_bps": mean, "mc_se_bps": se,
                    "closed_form_bps": exact, "z_score": (mean - exact) / se if se > 0 else np.nan,
                    "mc_probability": sums[2, j] / n,
                    "closed_form_probability": float(quote.trade_probability(sigma, lag, h)),
                })
    return pd.DataFrame(rows)


def plot_adverse_selection() -> None:
    """AS(L,h) against the lag for the half-spreads of Table 1."""
    lags = np.logspace(-2, np.log10(20), 300)
    figure, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
    for axis, asset in zip(axes, config.ASSETS):
        sigma = quote.asset_sigma(asset)
        for h in config.TABLE1_HALF_SPREADS:
            line, = axis.plot(lags, quote.adverse_selection(sigma, lags, h), label=f"h = {h} bps")
            axis.plot(config.TABLE1_LAGS, quote.adverse_selection(sigma, config.TABLE1_LAGS, h),
                      "o", color=line.get_color())
        axis.set_xscale("log")
        axis.set_xlabel("lag L (s)")
        axis.set_title(f"{asset}: AS(L,h)")
        axis.legend()
    axes[0].set_ylabel("bps of notional")
    report.save_figure(figure, "exp1_adverse_selection")


def main() -> None:
    """Run the checks of experiment 1 and save tables and figures."""
    comparison = table1_comparison()
    report.save_table(comparison, "exp1_table1_comparison")
    report.save_table(volatility_conventions(), "exp1_volatility_convention")
    report.save_table(lemma1_checks(), "exp1_lemma1_checks")
    report.save_table(proposition2_checks(), "exp1_proposition2_checks")
    report.save_table(small_lag_limit(), "exp1_small_lag_limit")
    monte_carlo = monte_carlo_strangle()
    report.save_table(monte_carlo, "exp1_monte_carlo")
    plot_adverse_selection()
    print(f"Table 1 cells: {len(comparison)}, matching the printed rounding: "
          f"{int(comparison.rounds_to_paper.sum())}, verdicts: {comparison.verdict.value_counts().to_dict()}")
    print(f"Monte Carlo: max |z-score| = {monte_carlo.z_score.abs().max():.2f}")


if __name__ == "__main__":
    main()
