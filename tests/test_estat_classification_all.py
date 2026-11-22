"""``estat classification, all``: score EVERY observation, not just the estimation sample.

``r_estat_classification.sthlp:41,87`` -- "display summary statistics for all observations in the data".
In Stata the ``if`` qualifier restricts FITTING while the dataset itself stays whole, and ``all``
scores the whole thing.

MEASURED on StataNow 19.5, with the fit restricted to ``if x2 > -2`` (246 of 270 usable rows)::

    estat classification         P_corr 66.539924  sens 58.536585  spec 73.571429
    estat classification, all    P_corr 66.296296  sens 59.375000  spec 72.535211

The denominators differ, 246 against 270, and that is the entire effect.

WHY THIS NEEDED A STRUCTURAL CHANGE: this package used to keep only the FILTERED frame, so ``all``
was guaranteed to equal the default and the option could not work at all -- a previous attempt was
written and reverted for exactly that reason. The estimator now stores ``result.source_data`` (the
pre-``subset`` frame) alongside ``result.model_data`` (the estimation sample), which is the distinction
Stata draws between "the data" and "the sample".
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, percent values.
STATA_DEFAULT = (66.539924, 58.536585, 73.571429)
STATA_ALL = (66.296296, 59.375000, 72.535211)


def _frame(seed: int = 8801) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 300
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    index = -0.3 + 0.8 * x1 - 0.4 * x2
    y = (rng.uniform(size=n) < 1.0 / (1.0 + np.exp(-index))).astype(float)
    frame = pd.DataFrame({"y": y, "x1": x1, "x2": x2})
    frame.loc[frame.index[:30], "x1"] = np.nan
    return frame


def _subset(frame: pd.DataFrame) -> pd.Series:
    return frame["x2"] > -2


@pytest.fixture(scope="module")
def restricted_result():
    frame = _frame()
    return ws.Logit.from_formula(
        "y ~ x1 + x2", frame, subset=_subset(frame)
    ).fit()


def _triple(row) -> tuple[float, float, float]:
    return (
        float(row.percent_correct),
        float(row.sensitivity),
        float(row.specificity),
    )


def test_the_default_matches_stata(restricted_result) -> None:
    for ours, expected in zip(_triple(ws.estat_classification(restricted_result)), STATA_DEFAULT):
        assert ours == pytest.approx(expected, rel=1e-6)


def test_all_matches_stata(restricted_result) -> None:
    """THE REGRESSION TEST: this needed `source_data`; without it the two rows were identical."""

    for ours, expected in zip(
        _triple(ws.estat_classification(restricted_result, all=True)), STATA_ALL
    ):
        assert ours == pytest.approx(expected, rel=1e-6)


def test_all_actually_changes_the_numbers(restricted_result) -> None:
    """A guard: if `all` were parsed and dropped the two would coincide.

    This is the assertion a previous attempt could not satisfy, which is how the missing frame was
    discovered.
    """

    default = _triple(ws.estat_classification(restricted_result))
    every = _triple(ws.estat_classification(restricted_result, all=True))
    assert max(abs(a - b) for a, b in zip(default, every)) > 1e-3


def test_the_result_keeps_both_frames(restricted_result) -> None:
    """The mechanism: `model_data` is the estimation sample, `source_data` the whole data."""

    frame = _frame()
    assert len(restricted_result.model_data) == 263
    assert len(restricted_result.source_data) == len(frame) == 300
    assert len(restricted_result.source_data) > len(restricted_result.model_data)


def test_without_a_subset_the_two_frames_are_the_same(restricted_result) -> None:
    """A model fitted on everything has nothing extra to score, so `all` must equal the default."""

    frame = _frame()
    result = ws.Logit.from_formula("y ~ x1 + x2", frame).fit()
    assert len(result.model_data) == len(result.source_data)
    np.testing.assert_allclose(
        _triple(ws.estat_classification(result)),
        _triple(ws.estat_classification(result, all=True)),
        rtol=1e-12,
    )


def test_all_scores_more_observations_than_the_default(restricted_result) -> None:
    """The table totals expose the denominators directly: 270 against 263."""

    default = ws.estat_classification(restricted_result)
    every = ws.estat_classification(restricted_result, all=True)
    default_total = float(default.table.loc["Total", "Total"])
    all_total = float(every.table.loc["Total", "Total"])
    assert all_total > default_total
    assert all_total == 270.0
