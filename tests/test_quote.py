"""Closed forms of Sections 4-6: values, signs, limits and input validation."""

import numpy as np
import pytest

from src import config, paper_values, quote
from src.gaussian import phi, psi

ETH = quote.asset_sigma("ETH")


def test_volatility_conversion_reproduces_column_a_of_table1() -> None:
    for asset, lag, a, *_ in paper_values.TABLE1:
        assert round(quote.asset_sigma(asset) * np.sqrt(lag), 3) == a


def test_unknown_asset_and_invalid_inputs_are_rejected() -> None:
    with pytest.raises(ValueError):
        quote.asset_sigma("BTC")
    with pytest.raises(AssertionError):
        quote.adverse_selection(ETH, 0.0, 0.5)
    with pytest.raises(AssertionError):
        quote.adverse_selection(ETH, 1.0, -0.5)


def test_adverse_selection_reproduces_table1() -> None:
    for asset, lag, _, *cells, probability in paper_values.TABLE1:
        sigma = quote.asset_sigma(asset)
        for h, printed in zip(config.TABLE1_HALF_SPREADS, cells):
            assert abs(float(quote.adverse_selection(sigma, lag, h)) - printed) <= 5.001e-4
        assert abs(float(quote.trade_probability(sigma, lag, 0.5)) - probability) <= 5.001e-4


def test_adverse_selection_at_zero_spread() -> None:
    assert float(quote.adverse_selection(ETH, 0.4, 0.0)) == pytest.approx(ETH * np.sqrt(0.8 / np.pi))


def test_adverse_selection_signs() -> None:
    d_lag, d_h, d_sigma = quote.adverse_selection_derivatives(ETH, 0.4, 0.5)
    assert d_lag > 0 and d_h < 0 and d_sigma > 0


@pytest.mark.parametrize("lag, h", [(0.05, 0.25), (0.4, 0.5), (12.0, 1.0)])
def test_derivatives_match_finite_differences(lag: float, h: float) -> None:
    step = 1e-6

    def value(s: float = ETH, t: float = lag, x: float = h) -> float:
        return float(quote.adverse_selection(s, t, x))

    numeric = (
        (value(t=lag + step) - value(t=lag - step)) / (2 * step),
        (value(x=h + step) - value(x=h - step)) / (2 * step),
        (value(s=ETH + step) - value(s=ETH - step)) / (2 * step),
    )
    np.testing.assert_allclose(quote.adverse_selection_derivatives(ETH, lag, h), numeric, rtol=1e-5)


def test_small_lag_asymptotic_converges() -> None:
    lags = np.array([0.05, 0.01, 0.002])
    ratio = quote.adverse_selection(ETH, lags, 1.0) / quote.adverse_selection_small_lag(ETH, lags, 1.0)
    errors = np.abs(ratio - 1.0)
    assert np.all(np.diff(errors) < 0) and errors[-1] < 0.01


def test_uniform_arrival_matches_quadrature_and_two_thirds_rule() -> None:
    for lag in (0.05, 0.4, 12.0):
        for h in (0.0, 0.5, 1.0):
            closed = float(quote.uniform_arrival_loss(ETH, lag, h))
            numeric = quote.uniform_arrival_loss_quadrature(ETH, lag, h)
            assert closed == pytest.approx(numeric, rel=1e-8, abs=1e-12)
    ratio = quote.uniform_arrival_loss(ETH, 0.4, 0.0) / quote.adverse_selection(ETH, 0.4, 0.0)
    assert float(ratio) == pytest.approx(2.0 / 3.0, rel=1e-14)


def test_estimation_error_floor() -> None:
    assert float(quote.estimation_error_loss(ETH, 0.4, 0.5, 0.0)) == pytest.approx(
        float(quote.adverse_selection(ETH, 0.4, 0.5)))
    floor = 2 * 0.25 * float(psi(0.5 / 0.25))
    values = quote.estimation_error_loss(ETH, np.array([1e-10, 1e-3, 0.4]), 0.5, 0.25)
    assert values[0] == pytest.approx(floor, rel=1e-6)
    assert np.all(values >= floor) and np.all(np.diff(values) > 0)


def test_profit_per_volume_limits() -> None:
    a = ETH * np.sqrt(0.4)
    assert float(quote.profit_per_informed_volume(ETH, 0.4, 0.0)) == pytest.approx(2 * float(phi(0.0)) * a)
    h = 40.0 * a
    assert float(quote.profit_per_informed_volume(ETH, 0.4, h)) == pytest.approx(a**2 / h, rel=3e-3)


def test_profit_per_volume_equals_loss_over_probability() -> None:
    expected = quote.adverse_selection(ETH, 2.0, 1.0) / quote.trade_probability(ETH, 2.0, 1.0)
    assert float(quote.profit_per_informed_volume(ETH, 2.0, 1.0)) == pytest.approx(float(expected))


def test_skew_formulas() -> None:
    base = float(quote.adverse_selection(ETH, 0.4, 0.5))
    assert quote.one_sided_skew_loss(ETH, 0.4, 0.5, 0.0) == pytest.approx(base)
    assert quote.shifted_skew_loss(ETH, 0.4, 0.5, 0.0) == pytest.approx(base)
    assert quote.one_sided_skew_loss(ETH, 1e-10, 0.5, 0.25) == pytest.approx(0.0, abs=1e-12)
    assert quote.one_sided_skew_loss(ETH, 1e-10, 0.5, 1.0) == pytest.approx(0.5, abs=1e-4)
    assert quote.shifted_skew_loss(ETH, 1e-10, 0.5, 1.0) == pytest.approx(0.5, abs=1e-4)


def test_zero_profit_root() -> None:
    assert quote.zero_profit_z(1.0) == pytest.approx(paper_values.Z_STAR_AT_ONE, abs=5e-5)
    roots = [quote.zero_profit_z(rho) for rho in config.EXP6_RHOS]
    assert np.all(np.diff(roots) < 0)
    for rho, z in zip(config.EXP6_RHOS, roots):
        assert rho * z == pytest.approx(2 * float(psi(z)), rel=1e-12)


def test_profit_rate_crosses_zero_at_root() -> None:
    h_star = ETH * np.sqrt(0.4) * quote.zero_profit_z(1.0)
    assert quote.maker_profit_rate(ETH, 0.4, h_star, 1.0, 1.0) == pytest.approx(0.0, abs=1e-12)
    assert quote.maker_profit_rate(ETH, 0.4, 0.9 * h_star, 1.0, 1.0) < 0
    assert quote.maker_profit_rate(ETH, 0.4, 1.1 * h_star, 1.0, 1.0) > 0
