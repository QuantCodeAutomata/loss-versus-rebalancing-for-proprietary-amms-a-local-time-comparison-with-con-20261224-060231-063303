"""Local-time estimators and the two-atom quote of Proposition 1(b)."""

import numpy as np
import pytest

from data import generate_synthetic as gs
from src import local_time as lt
from src.gaussian import phi_bar, psi


def test_occupation_local_time_of_linear_path_is_one() -> None:
    path = np.linspace(-1.0, 1.0, 20_001)
    assert lt.occupation_local_time(path, 0.0, 1e-4, 0.1) == pytest.approx(1.0, rel=2e-2)
    assert lt.occupation_local_time(path, 5.0, 1e-4, 0.1) == 0.0


def test_tanaka_residual_vanishes_away_from_the_level() -> None:
    path = np.linspace(0.0, 1.0, 101)
    assert lt.tanaka_local_time(path, 3.0) == 0.0
    assert lt.tanaka_local_time(path, -3.0) == pytest.approx(0.0, abs=1e-12)


def test_window_kernel_matches_reference_estimators() -> None:
    increments = gs.brownian_increments(gs.make_rng(1), 20, 1_000)
    result = lt.two_atom_windows(increments, np.array([0.3]), 1, 1.0)
    width = np.sqrt(1e-3)
    for window in range(increments.shape[0]):
        path = np.concatenate(([0.0], np.cumsum(increments[window])))
        half_lt = 0.5 * lt.occupation_local_time(path, 0.3, 1e-3, width)
        assert result[window, 0, 0] == pytest.approx(half_lt, rel=1e-12, abs=1e-12)
        assert result[window, 0, 2] == pytest.approx(max(path[-1] - 0.3, 0.0))


def test_ito_holdings_are_predictable() -> None:
    """A single jump across K+ must not be captured: holdings use the left end of the step."""
    increments = np.array([[1.0, 0.0]])
    result = lt.two_atom_windows(increments, np.array([0.5]), 1, 1.0)
    assert result[0, 0, 4] == 0.0 and result[0, 0, 5] == 0.0
    result = lt.two_atom_windows(np.array([[1.0, 1.0]]), np.array([0.5]), 1, 1.0)
    assert result[0, 0, 4] == 1.0 and result[0, 0, 5] == 0.0


def test_two_atom_means_match_psi_and_identity_holds_by_path() -> None:
    increments = gs.brownian_increments(gs.make_rng(2), 4_000, 2_000)
    levels = np.array([0.0, 0.5, 1.0])
    result = lt.two_atom_windows(increments, levels, 1, 1.0)
    for index, z in enumerate(levels):
        local = result[:, index, 0] + result[:, index, 1]
        payoff = result[:, index, 2] + result[:, index, 3]
        accounting = payoff - result[:, index, 4] + result[:, index, 5]
        for sample in (local, payoff, accounting):
            error = 4 * sample.std() / np.sqrt(sample.size) + 0.01
            assert sample.mean() == pytest.approx(2 * float(psi(z)), abs=error)
        assert np.sqrt(np.mean((local - accounting) ** 2)) < np.sqrt(np.mean((local - payoff) ** 2)) / 1.5


def test_pathwise_identity_error_shrinks_with_the_grid() -> None:
    increments = gs.brownian_increments(gs.make_rng(2), 1_000, 20_000)
    levels = np.array([0.5])
    errors = []
    for stride in (200, 20, 1):
        result = lt.two_atom_windows(increments, levels, stride, 1.0)[:, 0]
        accounting = result[:, 2] + result[:, 3] - result[:, 4] + result[:, 5]
        errors.append(np.sqrt(np.mean((result[:, :2].sum(1) - accounting) ** 2)))
    assert errors[0] > errors[1] > errors[2]
    assert errors[2] < 0.5 * errors[0]


def test_stride_uses_the_same_end_point() -> None:
    increments = gs.brownian_increments(gs.make_rng(3), 5, 1_000)
    fine = lt.two_atom_windows(increments, np.array([0.2]), 1, 1.0)
    coarse = lt.two_atom_windows(increments, np.array([0.2]), 10, 1.0)
    np.testing.assert_allclose(fine[:, 0, 2], coarse[:, 0, 2], rtol=1e-12)


def test_exact_variances_match_simulation() -> None:
    z = 0.4
    draws = gs.standard_normals(gs.make_rng(4), 2_000_000)
    half_lt = np.maximum(np.abs(draws) - z, 0.0) / 2.0
    payoff = np.maximum(draws - z, 0.0)
    var_half, var_payoff = lt.two_atom_variances(z)
    assert half_lt.var() == pytest.approx(var_half, rel=1e-2)
    assert payoff.var() == pytest.approx(var_payoff, rel=1e-2)
    assert var_half < var_payoff
    assert float(phi_bar(z)) > 0


def test_cumulative_lvr_is_non_decreasing_and_close_to_accounting() -> None:
    path = gs.brownian_path(gs.make_rng(5), 100_000)
    local, accounting = lt.cumulative_two_atom_lvr(path, 0.2, 1e-5, np.sqrt(1e-5))
    assert local.shape == accounting.shape == path.shape
    assert np.all(np.diff(local) >= 0) and local[0] == 0.0 and accounting[0] == 0.0
    assert np.max(np.abs(local - accounting)) < 0.15 * local[-1] + 0.05
