"""Comparison with printed values, verdicts and result files."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

RESULTS_DIR = Path(__file__).resolve().parent.parent / "results"


def matches_rounding(value: float, printed: float, decimals: int) -> bool:
    """True when ``value`` rounds to the printed number (half a unit of the last digit)."""
    return abs(value - printed) <= 0.5 * 10.0**-decimals * (1.0 + 1e-9)


def verdict(value: float, printed: float, decimals: int) -> str:
    """Verdict of a computed value against a printed one.

    reproduced: within the rounding of the printed number or within 10% with the same
    sign; not reproduced: opposite sign or more than 50% apart; otherwise partially.
    """
    if matches_rounding(value, printed, decimals):
        return "reproduced"
    if printed == 0.0 or value * printed < 0:
        return "not reproduced"
    relative = abs(value - printed) / abs(printed)
    if relative <= 0.10:
        return "reproduced"
    return "not reproduced" if relative > 0.50 else "partially reproduced"


def comparison_row(label: dict, value: float, printed: float, decimals: int) -> dict:
    """One row of a paper-comparison table: label columns, both values and the verdict."""
    return {
        **label,
        "computed": value,
        "paper": printed,
        "abs_diff": abs(value - printed),
        "rounds_to_paper": matches_rounding(value, printed, decimals),
        "verdict": verdict(value, printed, decimals),
    }


def save_table(table: pd.DataFrame, name: str, out_dir: Path = RESULTS_DIR) -> Path:
    """Write an aggregate table to ``out_dir/name.csv``."""
    assert not table.empty, f"refusing to save the empty table {name}"
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / f"{name}.csv"
    table.to_csv(path, index=False, float_format="%.10g")
    return path


def save_figure(figure: plt.Figure, name: str, out_dir: Path = RESULTS_DIR) -> Path:
    """Write a static figure to ``out_dir/name.png`` and close it."""
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / f"{name}.png"
    figure.tight_layout()
    figure.savefig(path, dpi=150)
    plt.close(figure)
    return path
