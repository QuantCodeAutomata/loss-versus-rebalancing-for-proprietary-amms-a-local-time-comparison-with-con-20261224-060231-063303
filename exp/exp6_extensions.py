"""Experiment 6: uniform arrival, estimation error, volatility uncertainty, zero-profit spread, skew.

Corollary 1, Remarks 2-3, Section 5.3 and Section 6, item 1.
"""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from data import generate_synthetic as synthetic
from src import config, paper_values, quote, report
from src.gaussian import gaussian_call, phi, psi, uniform_arrival_m


def uniform_arrival_check() -> pd.DataFrame:
    """Closed form of Corollary 1 against quadrature and Monte Carlo (ETH)."""
    sigma = quote.asset_sigma("ETH")
    rows = []
    for lag_index, lag in enumerate(config.EXP6_UNIFORM_LAGS):
        rng = synthetic.make_rng(6, 0, lag_index)
        arrival = lag * (1.0 - rng.random(config.EXP6_MC_DRAWS))
        moves = sigma * np.sqrt(arrival) * synthetic.standard_normals(rng, config.EXP6_MC_DRAWS)
        for h in config.EXP6_UNIFORM_HALF_SPREADS:
            payoff = np.maximum(np.abs(moves) - h, 0.0)
            closed = float(quote.uniform_arrival_loss(sigma, lag, h))
            quadrature = quote.uniform_arrival_loss_quadrature(sigma, lag, h)
            se = payoff.std(ddof=1) / np.sqrt(payoff.size)
            rows.append({
                "lag_s": lag, "h_bps": h, "closed_form_bps": closed, "quadrature_bps": quadrature,
                "quadrature_rel_error": quadrature / closed - 1,
                "mc_bps": payoff.mean(), "mc_se_bps": se,
                "z_score": (payoff.mean() - closed) / se if se > 0 else np.nan,
                "ratio_to_AS_at_u": closed / float(quote.adverse_selection(sigma, lag, h)),
            })
    return pd.DataFrame(rows)


def estimation_error_study() -> pd.DataFrame:
    """AS_tau against L with its limit 2 tau psi(h/tau), Remark 2, and a Monte Carlo check."""
    sigma = quote.asset_sigma("ETH")
    h = config.EXP6_TAU_HALF_SPREAD
    rows = []
    for tau_index, tau in enumerate(config.EXP6_TAUS):
        rng = synthetic.make_rng(6, 1, tau_index)
        value_move = synthetic.standard_normals(rng, config.EXP6_MC_DRAWS)
        error = tau * synthetic.standard_normals(rng, config.EXP6_MC_DRAWS)
        limit = float(2 * gaussian_call(h, tau)) if tau > 0 else 0.0
        for lag in config.EXP6_TAU_LAGS:
            charge = float(quote.estimation_error_loss(sigma, lag, h, tau))
            payoff = np.maximum(np.abs(sigma * np.sqrt(lag) * value_move + error) - h, 0.0)
            se = payoff.std(ddof=1) / np.sqrt(payoff.size)
            rows.append({
                "tau_bps": tau, "h_bps": h, "lag_s": lag, "AS_tau_bps": charge, "limit_bps": limit,
                "above_limit": charge >= limit, "mc_bps": payoff.mean(), "mc_se_bps": se,
                "z_score": (payoff.mean() - charge) / se if se > 0 else np.nan,
            })
    return pd.DataFrame(rows)


def volatility_uncertainty_study() -> pd.DataFrame:
    """E[2G(a)] for lognormal a against the two constant calibrations of Remark 3."""
    mean_a = quote.asset_sigma("ETH") * np.sqrt(config.EXP6_VOL_LAG)
    log_variance = np.log1p(config.EXP6_VOL_CV**2)
    nodes, weights = np.polynomial.hermite_e.hermegauss(config.EXP6_VOL_QUADRATURE_NODES)
    weights = weights / weights.sum()
    a = mean_a * np.exp(np.sqrt(log_variance) * nodes - log_variance / 2)
    assert np.isclose(weights @ a, mean_a, rtol=1e-10)
    rms_a = float(np.sqrt(weights @ a**2))
    rows = []
    for h in config.EXP6_VOL_HALF_SPREADS:
        expected = float(weights @ (2 * gaussian_call(h, a)))
        at_mean = float(2 * gaussian_call(h, mean_a))
        at_rms = float(2 * gaussian_call(h, rms_a))
        rows.append({
            "h_bps": h, "h_over_mean_a": h / mean_a, "expected_charge_bps": expected,
            "charge_at_mean_a_bps": at_mean, "charge_at_rms_a_bps": at_rms,
            "bias_mean_calibration": at_mean / expected - 1, "bias_rms_calibration": at_rms / expected - 1,
        })
    return pd.DataFrame(rows)


def zero_profit_table() -> pd.DataFrame:
    """z*(rho) and h* = sigma sqrt(L) z* for ETH (Section 5.3)."""
    sigma = quote.asset_sigma("ETH")
    rows = []
    for rho in config.EXP6_RHOS:
        z_star = quote.zero_profit_z(rho)
        for lag in config.EXP6_LAGS:
            h_star = sigma * np.sqrt(lag) * z_star
            rows.append({
                "rho": rho, "lag_s": lag, "z_star": z_star, "h_star_bps": h_star,
                "residual": rho * z_star - 2 * float(psi(z_star)),
                "profit_rate_at_h_star": quote.maker_profit_rate(sigma, lag, h_star, rho, 1.0),
                "profit_rate_at_zero": quote.maker_profit_rate(sigma, lag, 0.0, rho, 1.0),
            })
    return pd.DataFrame(rows)


def zero_profit_comparison() -> pd.DataFrame:
    """The z*(1) and h* values printed in Section 5.3."""
    sigma = quote.asset_sigma("ETH")
    rows = [report.comparison_row({"quantity": "z*(1)", "lag_s": np.nan, "rho": 1.0},
                                  quote.zero_profit_z(1.0), paper_values.Z_STAR_AT_ONE, 4)]
    for lag, at_one, at_four, at_quarter in paper_values.SECTION53_H_STAR:
        decimals = 1 if lag == 12.0 else 2
        for rho, printed in ((1.0, at_one), (4.0, at_four), (0.25, at_quarter)):
            h_star = sigma * np.sqrt(lag) * quote.zero_profit_z(rho)
            rows.append(report.comparison_row(
                {"quantity": "h* (bps)", "lag_s": lag, "rho": rho}, h_star, printed, decimals))
    return pd.DataFrame(rows)


def skew_study() -> pd.DataFrame:
    """Both skewed-quote formulas of Section 6, item 1, with the limit (delta - h)^+."""
    sigma = quote.asset_sigma("ETH")
    h = config.EXP6_SKEW_HALF_SPREAD
    rows = []
    for delta in config.EXP6_SKEWS:
        for lag in config.EXP6_SKEW_LAGS:
            rows.append({
                "delta_bps": delta, "h_bps": h, "lag_s": lag,
                "ask_lowered_bps": quote.one_sided_skew_loss(sigma, lag, h, delta),
                "both_shifted_bps": quote.shifted_skew_loss(sigma, lag, h, delta),
                "limit_bps": max(delta - h, 0.0),
            })
    return pd.DataFrame(rows)


def plot_results(zero_profit: pd.DataFrame) -> None:
    """AS_tau against L, z*(rho), and the uniform-arrival ratio."""
    sigma = quote.asset_sigma("ETH")
    figure, axes = plt.subplots(1, 3, figsize=(14, 4))
    lags = np.logspace(-4, np.log10(12), 200)
    for tau in config.EXP6_TAUS:
        curve = quote.estimation_error_loss(sigma, lags, config.EXP6_TAU_HALF_SPREAD, tau)
        axes[0].plot(lags, curve, label=f"tau = {tau} bps")
    axes[0].set(xscale="log", xlabel="lag L (s)", ylabel="AS_tau (bps)",
                title=f"Estimation error, h = {config.EXP6_TAU_HALF_SPREAD} bps")
    axes[0].legend()
    rhos = np.logspace(np.log10(0.25), np.log10(4), 100)
    axes[1].plot(rhos, [quote.zero_profit_z(rho) for rho in rhos], label="z*(rho)")
    points = zero_profit.drop_duplicates("rho")
    axes[1].plot(points.rho, points.z_star, "o", label="tabulated")
    axes[1].set(xscale="log", xlabel="rho = lambda_U / lambda_I", ylabel="z*",
                title="Zero-profit spread in units of sigma sqrt(L)")
    axes[1].set_xticks(points.rho, [f"{rho:g}" for rho in points.rho])
    axes[1].tick_params(axis="x", which="minor", bottom=False, labelbottom=False)
    axes[1].legend()
    z = np.linspace(0, 4, 200)
    axes[2].plot(z, uniform_arrival_m(z) / (3 * psi(z)), label="(2/3) M(z) / (2 psi(z))")
    axes[2].axhline(2 / 3, color="grey", linestyle=":", label="2/3")
    axes[2].set(xlabel="z = h / (sigma sqrt(L))", ylabel="AS_bar / AS", title="Uniform arrival")
    axes[2].legend()
    report.save_figure(figure, "exp6_extensions")


def main() -> None:
    """Run all checks of experiment 6 and save the tables."""
    assert np.isclose(uniform_arrival_m(0.0), 2 * phi(0.0), rtol=1e-14)
    tables = {
        "exp6_uniform_arrival": uniform_arrival_check(),
        "exp6_estimation_error": estimation_error_study(),
        "exp6_volatility_uncertainty": volatility_uncertainty_study(),
        "exp6_zero_profit": zero_profit_table(),
        "exp6_section53_comparison": zero_profit_comparison(),
        "exp6_skew": skew_study(),
    }
    for name, table in tables.items():
        report.save_table(table, name)
        print(f"\n== {name}\n{table.to_string(index=False)}")
    plot_results(tables["exp6_zero_profit"])


if __name__ == "__main__":
    main()
