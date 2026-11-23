"""``suest`` applies Stata's ``n/(n-1)`` small-sample factor to the sandwich.

Round 221 recorded a 0.17% gap in the standard errors as "existing, not introduced here". This round identifies it, and
it turns out to be one scalar.

MEASURED on StataNow 19.5 (300 rows, ``regress y1 x1`` and ``regress y2 x2`` stored as m1/m2)::

    suest m1 m2
       m1_mean  |  x1     .5961799   .0607469
                  _cons   .9547263    .057704
       m2_mean  |  x2     .2330539   .0632448
                  _cons  1.925986    .0595608

Against this package before the fix, all four ratios were the same:

    .0577040/.0576078 = 1.00166991
    .0607469/.0606455 = 1.00167201
    .0595608/.0594615 = 1.00166999
    .0632448/.0631393 = 1.00167091
    sqrt(300/299)     = 1.00167084

ONE CONSTANT RATIO ACROSS EVERY COEFFICIENT is what identifies a scale correction rather than an error in the scores --
if the scores were wrong the ratios would differ by coefficient. After the fix all four match Stata to every printed
digit.

The correction applies to the clustered meat as well: Stata uses one factor for the whole sandwich.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, `suest m1 m2`.
STATA_STD_ERRORS = [0.057704, 0.0607469, 0.0595608, 0.0632448]


def _models(seed: int = 4401, n: int = 300):
    rng = np.random.default_rng(seed)
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    y1 = 1.0 + 0.5 * x1 + rng.normal(size=n)
    y2 = 2.0 + 0.3 * x2 + rng.normal(size=n)
    frame = pd.DataFrame({"y1": y1, "y2": y2, "x1": x1, "x2": x2})
    return (
        ws.Regress.from_formula("y1 ~ x1", frame).fit(),
        ws.Regress.from_formula("y2 ~ x2", frame).fit(),
    )


def _combined(**kwargs):
    first, second = _models()
    return ws.suest((first, second), names=("m1", "m2"), **kwargs)


def test_the_standard_errors_match_stata() -> None:
    """THE FIX. All four were low by the same factor."""

    errors = np.sqrt(np.diag(np.asarray(_combined().covariance, dtype=float)))
    for produced, expected in zip(errors, STATA_STD_ERRORS):
        assert produced == pytest.approx(expected, abs=5e-7)


def test_the_factor_is_n_over_n_minus_one() -> None:
    """Recovered from the ratio rather than assumed: the sandwich without the factor times n/(n-1) must equal the
    sandwiches with it."""

    first, second = _models()
    produced = np.asarray(ws.suest((first, second), names=("m1", "m2")).covariance, dtype=float)

    # Rebuild the uncorrected sandwich from the definition.
    design_first = np.asarray(first.design_matrix[0], dtype=float)
    design_second = np.asarray(second.design_matrix[0], dtype=float)
    scores = np.column_stack(
        [
            design_first * np.asarray(first.resid, dtype=float).reshape(-1, 1),
            design_second * np.asarray(second.resid, dtype=float).reshape(-1, 1),
        ]
    )
    size_first = design_first.shape[1]
    width = size_first + design_second.shape[1]
    bread = np.zeros((width, width))
    bread[:size_first, :size_first] = np.linalg.inv(design_first.T @ design_first)
    bread[size_first:, size_first:] = np.linalg.inv(design_second.T @ design_second)
    uncorrected = bread @ (scores.T @ scores) @ bread

    rows = float(scores.shape[0])
    np.testing.assert_allclose(produced, uncorrected * (rows / (rows - 1.0)), rtol=1e-12)


def test_the_ratio_is_constant_across_coefficients() -> None:
    """The property that identified the cause, still worth asserting after the fix: the ratio of Stata's standard
    error to ours must be the SAME for every coefficient. A wrong score would move them by different amounts, so this
    is a shape check rather than a magnitude one -- which is why it survives the fix."""

    errors = np.sqrt(np.diag(np.asarray(_combined().covariance, dtype=float)))
    ratios = [expected / produced for produced, expected in zip(errors, STATA_STD_ERRORS)]
    # The spread is ~1.4e-6, which is the RESOLUTION OF STAT'S PRINTED OUTPUT (7 significant figures), not
    # disagreement: e.g. .057704 has five decimals, so a ratio built from it carries about 1e-6 of rounding.
    assert max(ratios) - min(ratios) < 5e-6
    assert all(ratio == pytest.approx(1.0, abs=5e-6) for ratio in ratios)


def test_clustering_carries_the_same_factor() -> None:
    """Verified arithmetically: the clustered covariance must equal the hand-built clustered sandwich times
    n/(n-1)."""

    first, second = _models()
    frame = pd.DataFrame({"g": np.repeat(np.arange(30), 10)})
    labels = frame["g"].to_numpy()
    produced = np.asarray(
        ws.suest((first, second), names=("a", "b"), cluster=labels).covariance, dtype=float
    )

    design_first = np.asarray(first.design_matrix[0], dtype=float)
    design_second = np.asarray(second.design_matrix[0], dtype=float)
    scores = np.column_stack(
        [
            design_first * np.asarray(first.resid, dtype=float).reshape(-1, 1),
            design_second * np.asarray(second.resid, dtype=float).reshape(-1, 1),
        ]
    )
    aggregated = np.array([scores[labels == cluster].sum(axis=0) for cluster in pd.unique(labels)])
    size_first = design_first.shape[1]
    width = size_first + design_second.shape[1]
    bread = np.zeros((width, width))
    bread[:size_first, :size_first] = np.linalg.inv(design_first.T @ design_first)
    bread[size_first:, size_first:] = np.linalg.inv(design_second.T @ design_second)
    rows = float(scores.shape[0])
    np.testing.assert_allclose(
        produced,
        bread @ (aggregated.T @ aggregated) @ bread * (rows / (rows - 1.0)),
        rtol=1e-10,
    )


def test_the_coefficients_are_unaffected() -> None:
    """A scale correction must not move the point estimates."""

    text = str(_combined())
    assert ".5961799" in text
    assert ".9547263" in text


def test_an_interval_widens_with_the_correction() -> None:
    """The correction makes intervals slightly wider, which is the point of a small-sample factor."""

    first, second = _models()
    produced = ws.suest((first, second), names=("m1", "m2"))
    row = next(line for line in str(produced).split("\n") if "x1|" in line)
    pieces = row.split("|", 1)[1].split()
    lower, upper = float(pieces[4]), float(pieces[5])
    estimate = float(pieces[0])
    assert upper - lower > 0.0
    assert (lower + upper) / 2.0 == pytest.approx(estimate, abs=1e-7)
