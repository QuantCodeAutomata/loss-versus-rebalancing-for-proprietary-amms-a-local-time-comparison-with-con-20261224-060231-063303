"""Integration tests of the experiment workflows on reduced simulation sizes."""

import numpy as np
import pytest

from data import generate_synthetic as synthetic
from exp import (exp1_quote_lvr, exp2_local_time, exp3_ladder, exp4_cfmm_blocks, exp5_per_volume,
                 exp6_extensions)
from src import cfmm, config, quote


def test_exp1_table_and_monte_carlo(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(config, "EXP1_MC_DRAWS", 200_000)
    comparison = exp1_quote_lvr.table1_comparison()
    # 2 assets x 5 lags x (a, four half-spreads, probability)
    assert len(comparison) == 60 and comparison.rounds_to_paper.all()
    monte_carlo = exp1_quote_lvr.monte_carlo_strangle()
    assert monte_carlo.z_score.abs().max() < 5.0
    conventions = exp1_quote_lvr.volatility_conventions()
    assert not conventions.empty
    assert exp1_quote_lvr.proposition2_checks().max_abs_difference.max() < 1e-6


def test_exp2_local_time_representation() -> None:
    grid = exp2_local_time.parameter_grid()
    z_levels, columns = np.unique(grid.z.to_numpy(), return_inverse=True)
    results = exp2_local_time.simulate(z_levels, 2_000)
    finest = results[config.EXP2_STEPS]
    table = exp2_local_time.expectation_table(grid, finest, columns)
    for name in ("local_time", "strangle", "accounting"):
        assert table[f"{name}_z_score"].abs().max() < 4.0
    pathwise = exp2_local_time.pathwise_table(grid, finest, columns)
    assert (pathwise.var_half_lt_plus < pathwise.var_payoff_plus).all()
    assert (pathwise.rmse_half_lt_vs_tanaka_bps < pathwise.rmse_half_lt_vs_payoff_bps).all()
    convergence = exp2_local_time.convergence_table(z_levels, results)
    errors = convergence.groupby("steps").rmse_vs_accounting_over_a.mean().sort_index()
    assert errors.is_monotonic_decreasing


def test_exp3_ladder_error_falls_with_the_mesh() -> None:
    errors = exp3_ladder.errors_of_paths(8, stride=100)
    summary = exp3_ladder.summarise(errors).sort_values("mesh")
    assert summary.mean_sup_error.is_monotonic_increasing
    orders = exp3_ladder.orders_table(errors).set_index("error")
    assert orders.loc["sup_error", "order_of_mean_error"] == pytest.approx(1.0, abs=0.35)


def test_exp4_block_simulation(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(config, "EXP4_CHAINS", 400)
    monkeypatch.setattr(config, "EXP4_BLOCKS_PER_CHAIN", 4_000)
    monkeypatch.setattr(config, "EXP4_BURN_IN_BLOCKS", 2_000)
    assert exp4_cfmm_blocks.table4_formula().rounds_to_paper.all()
    block, fee = 0.4, 5.0
    s = quote.asset_sigma("ETH") * np.sqrt(block)
    sums = exp4_cfmm_blocks.simulate_chains(synthetic.make_rng(4, 0, 1), s, cfmm.fee_band(fee))
    cell = exp4_cfmm_blocks.cell_statistics("ETH", block, fee, sums)
    assert cell["total_over_theory"] == pytest.approx(1.0, abs=0.03)
    assert cell["identity_max_rel_gap"] < 1e-8
    assert cell["simulated_share_pct"] == pytest.approx(cell["formula_share_pct"], abs=0.3)


def test_exp5_per_volume(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(config, "EXP5_MC_DRAWS", 200_000)
    assert exp5_per_volume.table3_comparison().rounds_to_paper.all()
    assert (exp5_per_volume.section52_values().verdict == "reproduced").all()
    assert (exp5_per_volume.section52_ratios().verdict == "reproduced").all()
    # Cells with few informed trades have no reliable standard error.
    monte_carlo = exp5_per_volume.monte_carlo().query("trades > 1000")
    assert monte_carlo.z_score.abs().max() < 5.0


def test_exp6_extensions(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(config, "EXP6_MC_DRAWS", 200_000)
    uniform = exp6_extensions.uniform_arrival_check()
    assert uniform.quadrature_rel_error.abs().max() < 1e-8
    assert uniform.query("mc_se_bps > 0 and h_bps < 1").z_score.abs().max() < 5.0
    assert exp6_extensions.estimation_error_study().above_limit.all()
    assert (exp6_extensions.zero_profit_comparison().verdict == "reproduced").all()
    zero_profit = exp6_extensions.zero_profit_table()
    assert zero_profit.residual.abs().max() < 1e-10
    assert (zero_profit.profit_rate_at_zero < 0).all()
    skew = exp6_extensions.skew_study()
    shortest = skew[skew.lag_s == skew.lag_s.min()]
    np.testing.assert_allclose(shortest.both_shifted_bps, shortest.limit_bps, atol=1e-6)
    volatility = exp6_extensions.volatility_uncertainty_study()
    assert volatility.query("h_bps == 0").bias_mean_calibration.abs().max() < 1e-10
