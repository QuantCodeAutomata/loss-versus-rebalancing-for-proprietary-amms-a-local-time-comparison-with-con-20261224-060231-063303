"""Closed forms for the expected LVR of a PropAMM quote (Sections 4-6)."""

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.integrate import quad
from scipy.optimize import brentq

from src import config
from src.gaussian import mills_ratio, phi, phi_bar, psi, uniform_arrival_m


def sigma_per_second(annual_vol: float) -> float:
    """Per-second log-price volatility in bps/sqrt(s) from an annual fraction."""
    assert annual_vol > 0
    return annual_vol * config.BPS_PER_UNIT / np.sqrt(config.SECONDS_PER_YEAR)


def asset_sigma(asset: str) -> float:
    """Per-second volatility (bps/sqrt(s)) of 'ETH' or 'SOL'."""
    if asset == "ETH":
        return sigma_per_second(config.ANNUAL_VOL_ETH)
    if asset == "SOL":
        return sigma_per_second(config.ANNUAL_VOL_SOL)
    raise ValueError(f"unknown asset {asset!r}")


def _validate(sigma: float, lag: ArrayLike, h: ArrayLike) -> None:
    assert sigma > 0, "sigma must be positive"
    assert np.all(np.asarray(lag) > 0), "the lag must be positive"
    assert np.all(np.asarray(h) >= 0), "the half-spread must be non-negative"


def adverse_selection(sigma: float, lag: ArrayLike, h: ArrayLike) -> NDArray[np.float64]:
    """AS(L,h) = 2 sigma sqrt(L) psi(h / (sigma sqrt(L))), equation (11), in bps."""
    _validate(sigma, lag, h)
    a = sigma * np.sqrt(np.asarray(lag, dtype=float))
    return 2.0 * a * psi(np.asarray(h, dtype=float) / a)


def adverse_selection_derivatives(sigma: float, lag: float, h: float) -> tuple[float, float, float]:
    """(dAS/dL, dAS/dh, dAS/dsigma) of Proposition 2(ii)."""
    _validate(sigma, lag, h)
    z = h / (sigma * np.sqrt(lag))
    return (
        float(sigma * phi(z) / np.sqrt(lag)),
        float(-2.0 * phi_bar(z)),
        float(2.0 * np.sqrt(lag) * phi(z)),
    )


def adverse_selection_small_lag(sigma: float, lag: ArrayLike, h: float) -> NDArray[np.float64]:
    """Leading term 2 a^3 h^-2 phi(h/a) of AS as L -> 0 with h > 0, Proposition 2(iii)."""
    assert h > 0, "the small-lag asymptotic requires h > 0"
    a = sigma * np.sqrt(np.asarray(lag, dtype=float))
    return 2.0 * a**3 / h**2 * phi(h / a)


def trade_probability(sigma: float, lag: ArrayLike, h: ArrayLike) -> NDArray[np.float64]:
    """Probability 2 phi_bar(z) that the informed taker trades, Proposition 2(iv)."""
    _validate(sigma, lag, h)
    return 2.0 * phi_bar(np.asarray(h, dtype=float) / (sigma * np.sqrt(lag)))


def uniform_arrival_loss(sigma: float, lag: ArrayLike, h: ArrayLike) -> NDArray[np.float64]:
    """Expected loss (2/3) sigma sqrt(L) M(z) for uniform arrival, Corollary 1."""
    _validate(sigma, lag, h)
    a = sigma * np.sqrt(np.asarray(lag, dtype=float))
    return 2.0 / 3.0 * a * uniform_arrival_m(np.asarray(h, dtype=float) / a)


def uniform_arrival_loss_quadrature(sigma: float, lag: float, h: float) -> float:
    """(1/L) int_0^L AS(t,h) dt by adaptive quadrature (scipy.integrate.quad).

    The substitution t = L u^2 removes the sqrt(t) endpoint behaviour.
    """
    _validate(sigma, lag, h)

    def integrand(u: float) -> float:
        if u == 0.0:
            return 0.0
        return 2.0 * u * float(adverse_selection(sigma, lag * u * u, h))

    value, _ = quad(integrand, 0.0, 1.0, epsabs=0.0, epsrel=1e-12, limit=200)
    return value


def estimation_error_loss(sigma: float, lag: ArrayLike, h: float, tau: float) -> NDArray[np.float64]:
    """AS_tau = 2 sqrt(sigma^2 L + tau^2) psi(h / sqrt(sigma^2 L + tau^2)), Remark 2."""
    _validate(sigma, lag, h)
    assert tau >= 0
    total = np.sqrt(sigma**2 * np.asarray(lag, dtype=float) + tau**2)
    return 2.0 * total * psi(h / total)


def profit_per_informed_volume(sigma: float, lag: ArrayLike, h: ArrayLike) -> NDArray[np.float64]:
    """m(L,h) = a psi(z) / phi_bar(z), equation (15).

    Computed as a (1/R(z) - z) with R the Mills ratio, which does not underflow.
    """
    _validate(sigma, lag, h)
    a = sigma * np.sqrt(np.asarray(lag, dtype=float))
    z = np.asarray(h, dtype=float) / a
    return a * (1.0 / mills_ratio(z) - z)


def one_sided_skew_loss(sigma: float, lag: float, h: float, delta: float) -> float:
    """Ask lowered by delta, bid unchanged: a [psi(h/a) + psi((h-delta)/a)], Section 6, item 1."""
    _validate(sigma, lag, h)
    a = sigma * np.sqrt(lag)
    return float(a * (psi(h / a) + psi((h - delta) / a)))


def shifted_skew_loss(sigma: float, lag: float, h: float, delta: float) -> float:
    """Both quotes shifted by delta: a [psi((h-delta)/a) + psi((h+delta)/a)], Section 6, item 1."""
    _validate(sigma, lag, h)
    a = sigma * np.sqrt(lag)
    return float(a * (psi((h - delta) / a) + psi((h + delta) / a)))


def zero_profit_z(rho: float) -> float:
    """Root z* of rho z = 2 psi(z), Section 5.3.

    f(z) = rho z - 2 psi(z) has derivative rho + 2 phi_bar(z) > 0 and f(0) < 0,
    so the root is unique and positive.
    """
    assert rho > 0
    upper = 2.0 * float(psi(0.0)) / rho
    return brentq(lambda z: rho * z - 2.0 * float(psi(z)), 0.0, upper, xtol=1e-15)


def maker_profit_rate(
    sigma: float, lag: float, h: float, lambda_u: float, lambda_i: float, update_cost_rate: float = 0.0
) -> float:
    """lambda_U h - lambda_I AS(L,h) - c nu, Section 5.3."""
    return lambda_u * h - lambda_i * float(adverse_selection(sigma, lag, h)) - update_cost_rate
