"""Verdict thresholds, result writers and the synthetic-data generators."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

from data import generate_synthetic as gs
from src import report


@pytest.mark.parametrize("value, printed, decimals, expected", [
    (0.2004, 0.200, 3, "reproduced"),
    (0.0004, 0.000, 3, "reproduced"),
    (1.05, 1.0, 1, "reproduced"),
    (1.3, 1.0, 3, "partially reproduced"),
    (1.6, 1.0, 3, "not reproduced"),
    (-0.2, 0.2, 3, "not reproduced"),
    (0.01, 0.0, 3, "not reproduced"),
])
def test_verdict_thresholds(value: float, printed: float, decimals: int, expected: str) -> None:
    assert report.verdict(value, printed, decimals) == expected


def test_comparison_row_and_writers(tmp_path: Path) -> None:
    row = report.comparison_row({"asset": "ETH"}, 0.5, 0.5, 3)
    assert row["asset"] == "ETH" and row["rounds_to_paper"] and row["abs_diff"] == 0.0
    path = report.save_table(pd.DataFrame([row]), "table", tmp_path)
    assert pd.read_csv(path).loc[0, "computed"] == 0.5
    figure, axis = plt.subplots()
    axis.plot([0, 1])
    assert report.save_figure(figure, "figure", tmp_path).stat().st_size > 0
    with pytest.raises(AssertionError):
        report.save_table(pd.DataFrame(), "empty", tmp_path)


def test_generators_are_reproducible_and_scaled() -> None:
    first = gs.brownian_increments(gs.make_rng(1, 2), 100, 1_000, horizon=2.0, sigma=3.0)
    second = gs.brownian_increments(gs.make_rng(1, 2), 100, 1_000, horizon=2.0, sigma=3.0)
    np.testing.assert_array_equal(first, second)
    assert first.sum(axis=1).std() == pytest.approx(3.0 * np.sqrt(2.0), rel=0.2)
    assert gs.brownian_path(gs.make_rng(0), 10).shape == (11,)


def test_arrival_times_and_random_scale() -> None:
    times = gs.uniform_arrival_times(gs.make_rng(3), 0.4, 100_000)
    assert times.min() > 0 and times.max() <= 0.4
    assert times.mean() == pytest.approx(0.2, rel=1e-2)
    scale = gs.lognormal_scale(gs.make_rng(4), 2.0, 0.5, 1_000_000)
    assert scale.min() > 0
    assert scale.mean() == pytest.approx(2.0, rel=1e-2)
    assert scale.std() / scale.mean() == pytest.approx(0.5, rel=2e-2)
    with pytest.raises(AssertionError):
        gs.lognormal_scale(gs.make_rng(4), 0.0, 0.5, 10)
