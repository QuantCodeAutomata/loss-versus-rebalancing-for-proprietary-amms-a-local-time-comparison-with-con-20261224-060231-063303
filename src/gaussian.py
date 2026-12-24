"""Gaussian functions of Section 2.1 and Lemma 1, stable in the far tail."""

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.special import erfcx
from scipy.stats import norm


def phi(z: ArrayLike) -> NDArray[np.float64]:
    """Standard normal density."""
    return norm.pdf(z)


def phi_bar(z: ArrayLike) -> NDArray[np.float64]:
    """Standard normal upper tail 1 - Phi(z) (scipy.stats.norm.sf)."""
    return norm.sf(z)


def mills_ratio(z: ArrayLike) -> NDArray[np.float64]:
    """Mills ratio R(z) = phi_bar(z)/phi(z) through scipy.special.erfcx, for z >= 0."""
    z = np.asarray(z, dtype=float)
    assert np.all(z >= 0), "mills_ratio is evaluated for z >= 0 only"
    return np.sqrt(np.pi / 2.0) * erfcx(z / np.sqrt(2.0))


def psi(z: ArrayLike) -> NDArray[np.float64]:
    """psi(z) = phi(z) - z phi_bar(z), equation (1).

    Evaluated as phi(|z|) (1 - |z| R(|z|)) plus max(-z, 0), which uses
    psi(z) = psi(-z) - z and avoids cancellation in the right tail.
    """
    z = np.asarray(z, dtype=float)
    absolute = np.abs(z)
    return phi(absolute) * (1.0 - absolute * mills_ratio(absolute)) + np.maximum(-z, 0.0)


def gaussian_call(h: ArrayLike, a: ArrayLike) -> NDArray[np.float64]:
    """E[(D - h)^+] for D ~ N(0, a^2): a psi(h/a) (Lemma 1)."""
    h = np.asarray(h, dtype=float)
    a = np.asarray(a, dtype=float)
    assert np.all(a > 0), "the standard deviation a must be positive"
    return a * psi(h / a)


def uniform_arrival_m(z: ArrayLike) -> NDArray[np.float64]:
    """M(z) = (2 + z^2) phi(z) - z (3 + z^2) phi_bar(z), equation (12), for z >= 0."""
    z = np.asarray(z, dtype=float)
    return phi(z) * ((2.0 + z**2) - z * (3.0 + z**2) * mills_ratio(z))
