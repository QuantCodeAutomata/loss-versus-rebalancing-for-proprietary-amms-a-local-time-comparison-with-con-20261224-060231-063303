"""Constant-product pool with fee and blocks (Section 3.1, Appendix B)."""

import numpy as np
import pytest

from data import generate_synthetic as gs
from src import cfmm, paper_values, quote


def test_beta_and_fee_band() -> None:
    assert cfmm.BETA == pytest.approx(paper_values.BETA, abs=5e-5)
    assert cfmm.fee_band(30.0) == pytest.approx(30.045, abs=1e-3)
    assert cfmm.fee_band(0.0) == 0.0


def test_formula_reproduces_table4() -> None:
    for asset, block, *shares in paper_values.TABLE4:
        for fee, printed in zip((1.0, 5.0, 30.0), shares):
            value = 100 * cfmm.arbitrageur_share(quote.asset_sigma(asset), block, fee)
            assert abs(value - printed) <= 0.0501


def test_run_blocks_matches_a_plain_loop() -> None:
    returns = 2.0 * gs.standard_normals(gs.make_rng(7), (3, 500))
    chi = np.array([0.0, 1.0, -1.0])
    reference_state = chi.copy()
    sums = cfmm.run_blocks(chi, returns, 1.5)
    for chain in range(3):
        state = reference_state[chain]
        overshoots, cross = [], 0.0
        for r in returns[chain]:
            cross += state * r
            state += r
            if abs(state) > 1.5:
                overshoots.append(abs(state) - 1.5)
                state = 1.5 * np.sign(state)
        assert chi[chain] == pytest.approx(state)
        assert sums[chain, 0] == pytest.approx(sum(overshoots))
        assert sums[chain, 1] == pytest.approx(sum(d * d for d in overshoots))
        assert sums[chain, 3] == len(overshoots)
        assert sums[chain, 4] == pytest.approx(cross)
    assert np.all(np.abs(chi) <= 1.5)


def test_zero_fee_overshoot_is_the_absolute_return() -> None:
    returns = gs.standard_normals(gs.make_rng(8), (4, 50_000))
    sums = cfmm.run_blocks(np.zeros(4), returns, 0.0)
    assert sums[:, 0].sum() == pytest.approx(np.abs(returns).sum())
    ratio = cfmm.overshoot_ratio(sums[:, 0].sum(), sums[:, 1].sum())
    assert ratio == pytest.approx(np.sqrt(np.pi / 8), rel=1e-2)


def test_total_lvr_and_split_for_small_xi() -> None:
    s, g = 1.0, 5.0
    rng = gs.make_rng(9)
    chi = g * (2 * rng.random(400) - 1)
    sums = cfmm.run_blocks(chi, s * gs.standard_normals(rng, (400, 20_000)), g)
    fees, profit = cfmm.split_of_lvr(sums[:, 0].sum(), sums[:, 1].sum(), g)
    assert (fees + profit) / (sums[:, 2].sum() / 8) == pytest.approx(1.0, abs=0.03)
    kappa = cfmm.BETA * s / g
    assert profit / (fees + profit) == pytest.approx(kappa / (1 + kappa), rel=0.05)


def test_ratio_standard_error_of_constant_ratio_is_zero() -> None:
    numerator = np.array([1.0, 2.0, 3.0])
    assert cfmm.ratio_standard_error(numerator, 2 * numerator) == pytest.approx(0.0, abs=1e-15)
    with pytest.raises(AssertionError):
        cfmm.overshoot_ratio(0.0, 0.0)


def test_stationary_overshoot_ratio_has_the_paper_limits() -> None:
    assert cfmm.stationary_overshoot_ratio(0.0, 100) == pytest.approx(np.sqrt(np.pi / 8), rel=1e-12)
    assert cfmm.stationary_overshoot_ratio(10.0, 400) == pytest.approx(cfmm.BETA, rel=2e-3)


def test_simulated_overshoot_ratio_matches_the_stationary_law() -> None:
    g = 0.2
    rng = gs.make_rng(99)
    chi = gs.uniform_mispricing(rng, g, 200)
    sums = cfmm.run_blocks(chi, gs.standard_normals(rng, (200, 5_000)), g).sum(axis=0)
    simulated = cfmm.overshoot_ratio(sums[0], sums[1])
    assert simulated == pytest.approx(cfmm.stationary_overshoot_ratio(g, 200), rel=5e-3)
