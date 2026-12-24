"""Static ladder of Proposition 1(c)-(d) against the continuous depth profile."""

import numpy as np
import pytest

from data import generate_synthetic as gs
from src import ladder


def test_holdings_are_non_increasing_with_the_stated_derivative() -> None:
    k = np.linspace(-1.5, 1.5, 3_001)
    values = ladder.holdings(k)
    assert np.all(np.diff(values) <= 0)
    assert values[0] == pytest.approx(0.5) and values[-1] == pytest.approx(-0.5)
    derivative = np.gradient(values, k)
    np.testing.assert_allclose(derivative, -ladder.depth_density(k), atol=2e-3)


def test_ladder_sizes_sum_to_total_variation() -> None:
    totals = [ladder.ladder_strikes(mesh)[1].sum() for mesh in (0.4, 0.1, 0.025)]
    errors = np.abs(np.array(totals) - 1.0)
    assert np.all(np.diff(errors) < 0) and errors[-1] < 2e-4


def test_mesh_must_divide_the_support() -> None:
    with pytest.raises(AssertionError):
        ladder.ladder_strikes(0.3)


def test_mmrz_of_a_constant_path() -> None:
    value = ladder.mmrz_lvr(np.zeros(1_001), 2.0, 1e-3)
    assert value[0] == 0.0 and value[-1] == pytest.approx(0.5 * 4.0 * 0.75)


def test_ladder_and_mmrz_on_a_linear_path() -> None:
    path = np.linspace(-1.0, 1.0, 200_001)
    dt = 2.0 / 200_000
    assert ladder.mmrz_lvr(path, 1.0, dt)[-1] == pytest.approx(0.5, rel=1e-6)
    assert ladder.ladder_lvr(path, 0.05, 1.0, dt, 0.01)[-1] == pytest.approx(0.5, rel=1e-2)


def test_ladder_error_shrinks_with_the_mesh() -> None:
    path = gs.brownian_path(gs.make_rng(6), 100_000)
    rows = ladder.path_errors(path, (0.4, 0.05), 1.0, 1e-5, np.sqrt(1e-5))
    assert [row["mesh"] for row in rows] == [0.4, 0.05]
    assert rows[1]["sup_error"] < rows[0]["sup_error"]
    assert {"mmrz_T", "ladder_T", "error_t0.25", "error_t0.5", "error_t1.0"} <= set(rows[0])


def test_band_wider_than_mesh_is_rejected() -> None:
    with pytest.raises(AssertionError):
        ladder.ladder_lvr(np.zeros(10), 0.1, 1.0, 0.1, 0.2)


def test_convergence_order_of_exact_power_law() -> None:
    meshes = np.array([0.4, 0.2, 0.1])
    assert ladder.convergence_order(meshes, 3.0 * meshes**2) == pytest.approx(2.0)
