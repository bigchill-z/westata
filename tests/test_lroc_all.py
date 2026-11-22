"""``lroc ..., all`` / ``estat auc ..., all``: score the whole dataset, not just the sample.

``lroc.sthlp:41,108`` -- "compute area under ROC curve and graph curve for all observations in the
data". Same distinction as ``estat classification, all``: Stata's ``if`` restricts FITTING while the
dataset stays whole.

MEASURED on StataNow 19.5 with the fit restricted to ``if x2 > -2``::

    lroc, nograph        area = 0.70940767
    lroc, all nograph    area = 0.70807658

Both now match to every printed digit. The extra rows come from ``result.source_data``, the pre-subset
frame added for ``estat classification, all`` -- the mechanism transferred without modification, which
is the point of having stored it.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5.
STATA_DEFAULT = 0.70940767
STATA_ALL = 0.70807658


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


@pytest.fixture(scope="module")
def restricted_result():
    frame = _frame()
    return ws.Logit.from_formula(
        "y ~ x1 + x2", frame, subset=frame["x2"] > -2
    ).fit()


def test_the_default_area_matches_stata(restricted_result) -> None:
    assert float(ws.estat_auc(restricted_result).area) == pytest.approx(
        STATA_DEFAULT, rel=1e-7
    )


def test_the_all_area_matches_stata(restricted_result) -> None:
    assert float(ws.estat_auc(restricted_result, all=True).area) == pytest.approx(
        STATA_ALL, rel=1e-7
    )


def test_all_actually_changes_the_area(restricted_result) -> None:
    """The assertion that proves the option is wired, not merely accepted."""

    default = float(ws.estat_auc(restricted_result).area)
    every = float(ws.estat_auc(restricted_result, all=True).area)
    assert abs(default - every) > 1e-4


def test_all_scores_more_observations(restricted_result) -> None:
    """`r(N)` exposes the denominators: 270 against 263."""

    assert int(ws.estat_auc(restricted_result).n) == 263
    assert int(ws.estat_auc(restricted_result, all=True).n) == 270


def test_without_a_subset_all_equals_the_default() -> None:
    """A model fitted on everything has nothing extra to score."""

    frame = _frame()
    result = ws.Logit.from_formula("y ~ x1 + x2", frame).fit()
    np.testing.assert_allclose(
        float(ws.estat_auc(result).area),
        float(ws.estat_auc(result, all=True).area),
        rtol=1e-12,
    )


def test_a_probit_fit_also_honours_all() -> None:
    """The dispatch is shared by logit and probit, so the frame retention must be too."""

    frame = _frame()
    result = ws.Probit.from_formula(
        "y ~ x1 + x2", frame, subset=frame["x2"] > -2
    ).fit()
    default = float(ws.estat_auc(result).area)
    every = float(ws.estat_auc(result, all=True).area)
    assert abs(default - every) > 1e-4
    assert every == pytest.approx(STATA_ALL, rel=1e-3)
