"""Properties of psi, Phi_bar and M (Lemma 1, equation (12))."""

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.stats import norm

from src.gaussian import gaussian_call, mills_ratio, phi, phi_bar, psi, uniform_arrival_m

Z_GRID = np.linspace(-3.0, 6.0, 37)


def test_psi_at_zero_equals_density_at_zero() -> None:
    assert float(psi(0.0)) == pytest.approx(1.0 / np.sqrt(2.0 * np.pi), rel=1e-15)


def test_psi_matches_definition() -> None:
    direct = norm.pdf(Z_GRID) - Z_GRID * norm.sf(Z_GRID)
    np.testing.assert_allclose(psi(Z_GRID), direct, rtol=1e-7, atol=1e-15)


def test_psi_derivatives_are_minus_tail_and_density() -> None:
    step = 1e-4
    first = (psi(Z_GRID + step) - psi(Z_GRID - step)) / (2 * step)
    second = (psi(Z_GRID + step) - 2 * psi(Z_GRID) + psi(Z_GRID - step)) / step**2
    np.testing.assert_allclose(first, -phi_bar(Z_GRID), atol=1e-7)
    np.testing.assert_allclose(second, phi(Z_GRID), atol=1e-6)


def test_psi_positive_decreasing_and_stable_in_far_tail() -> None:
    values = psi(np.linspace(0.0, 35.0, 200))
    assert np.all(values > 0) and np.all(np.diff(values) < 0)
    z = 30.0
    assert float(psi(z) * z**2 / phi(z)) == pytest.approx(1.0, abs=4.0 / z**2)


def test_mills_ratio_matches_tail_over_density() -> None:
    z = np.linspace(0.0, 8.0, 17)
    np.testing.assert_allclose(mills_ratio(z), norm.sf(z) / norm.pdf(z), rtol=1e-12)
    with pytest.raises(AssertionError):
        mills_ratio(-1.0)


@pytest.mark.parametrize("h, a", [(0.0, 1.0), (0.3, 0.25), (2.0, 0.7), (1.0, 4.0)])
def test_gaussian_call_matches_quadrature(h: float, a: float) -> None:
    value, _ = quad(lambda d: (d - h) * norm.pdf(d, scale=a), h, h + 40 * a, epsabs=0, epsrel=1e-12)
    assert float(gaussian_call(h, a)) == pytest.approx(value, rel=1e-9)


def test_gaussian_call_rejects_zero_scale() -> None:
    with pytest.raises(AssertionError):
        gaussian_call(1.0, 0.0)


def test_uniform_arrival_m_at_zero_and_positivity() -> None:
    assert float(uniform_arrival_m(0.0)) == pytest.approx(2.0 * float(phi(0.0)), rel=1e-15)
    values = uniform_arrival_m(np.linspace(0.0, 20.0, 100))
    assert np.all(values > 0) and np.all(np.diff(values) < 0)
