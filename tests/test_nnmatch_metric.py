"""``teffects nnmatch ..., metric()``: the scaling matrix changes WHO counts as a neighbour.

``teffects_nnmatch.sthlp:106-109``::

    mahalanobis       inverse sample covariate covariance; the default
    ivariance         inverse DIAGONAL sample covariate covariance
    euclidean         identity
    matrix matname    user-supplied scaling matrix

MEASURED on StataNow 19.5 (300 rows, covariates correlated by construction so the three disagree)::

    mahalanobis  ATE 2.0044479933   se 0.1353701463
    euclidean    ATE 2.0251120997   se 0.1357182281
    ivariance    ATE 2.0092929605   se 0.1408072608

All three now match to ~1e-11.

WHY THE FIXTURE IS CORRELATED ON PURPOSE: with independent standardised covariates the sample covariance
is close to a multiple of the identity, so ``euclidean`` and ``mahalanobis`` pick almost the same
neighbours and the test would pass even if ``metric`` were ignored. ``x2 = 2*n + 0.5*x1`` gives the scaling
matrix something to do.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5.
STATA = {
    "mahalanobis": (2.0044479933, 0.1353701463),
    "euclidean": (2.0251120997, 0.1357182281),
    "ivariance": (2.0092929605, 0.1408072608),
}


def _frame(seed: int = 3311) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 300
    x1 = rng.normal(size=n)
    # Deliberately correlated with x1 and with unequal variance, so the three metrics differ.
    x2 = rng.normal(size=n) * 2.0 + 0.5 * x1
    probability = 1.0 / (1.0 + np.exp(-(-0.2 + 0.8 * x1 + 0.3 * x2)))
    treated = (rng.uniform(size=n) < probability).astype(float)
    y = 1.0 + 2.0 * treated + 0.5 * x1 + 0.3 * x2 + rng.normal(size=n)
    return pd.DataFrame({"y": y, "tr": treated, "x1": x1, "x2": x2})


def _fit(metric: str):
    frame = _frame()
    return ws.NearestNeighbourMatching.from_variables(
        "y", "tr", frame, covariates=["x1", "x2"], metric=metric
    ).fit()


@pytest.mark.parametrize("metric", ["mahalanobis", "euclidean", "ivariance"])
def test_each_metric_matches_stata(metric: str) -> None:
    result = _fit(metric)
    assert float(result.estimate) == pytest.approx(STATA[metric][0], rel=1e-9)


def test_the_metrics_give_different_answers() -> None:
    """THE POINT OF THE OPTION. If it were parsed and dropped all three would coincide."""

    estimates = {metric: float(_fit(metric).estimate) for metric in STATA}
    pairs = [
        ("mahalanobis", "euclidean"),
        ("mahalanobis", "ivariance"),
        ("euclidean", "ivariance"),
    ]
    for left, right in pairs:
        assert abs(estimates[left] - estimates[right]) > 1e-4


def test_the_default_metric_is_mahalanobis() -> None:
    """Stata's default is the full inverse covariance, not the diagonal or the identity."""

    frame = _frame()
    default = ws.NearestNeighbourMatching.from_variables(
        "y", "tr", frame, covariates=["x1", "x2"]
    ).fit()
    explicit = ws.NearestNeighbourMatching.from_variables(
        "y", "tr", frame, covariates=["x1", "x2"], metric="mahalanobis"
    ).fit()
    assert float(default.estimate) == pytest.approx(
        float(explicit.estimate), rel=1e-14
    )


def test_euclidean_ignores_the_covariance_structure() -> None:
    """`euclidean` uses the identity, so rescaling one covariate must CHANGE its matches.

    Under `mahalanobis` the same rescaling leaves the neighbours PICKED unchanged in this
    two-dimensional case only if the covariance scales identically -- so this asserts the weaker, safer
    property that euclidean responds to the rescaling while mahalanobis is scale-invariant.
    """

    frame = _frame()
    rescaled = frame.copy()
    rescaled["x2"] = rescaled["x2"] * 3.0

    euclidean_before = ws.NearestNeighbourMatching.from_variables(
        "y", "tr", frame, covariates=["x1", "x2"], metric="euclidean"
    ).fit()
    euclidean_after = ws.NearestNeighbourMatching.from_variables(
        "y", "tr", rescaled, covariates=["x1", "x2"], metric="euclidean"
    ).fit()
    assert abs(float(euclidean_after.estimate) - float(euclidean_before.estimate)) > 1e-6

    mahalanobis_before = ws.NearestNeighbourMatching.from_variables(
        "y", "tr", frame, covariates=["x1", "x2"], metric="mahalanobis"
    ).fit()
    mahalanobis_after = ws.NearestNeighbourMatching.from_variables(
        "y", "tr", rescaled, covariates=["x1", "x2"], metric="mahalanobis"
    ).fit()
    assert float(mahalanobis_after.estimate) == pytest.approx(
        float(mahalanobis_before.estimate), rel=1e-10
    )


def test_an_unknown_metric_is_refused() -> None:
    """`metric(matrix matname)` takes a user matrix with no array spelling here; say so rather than
    silently falling back to the default."""

    frame = _frame()
    model = ws.NearestNeighbourMatching.from_variables(
        "y", "tr", frame, covariates=["x1", "x2"], metric="cosine"
    )
    with pytest.raises(Exception, match="metric"):
        model.fit()
