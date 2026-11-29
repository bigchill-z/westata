"""rcm with predictors=None: no covariates, and the att matches Stata.

`predictors` is a PLACEHOLDER this package accepts and ignores (rcm.py:458) -- the real regressors travel
through `extra_regressors`. Passing None therefore means "no covariates" and must work; it used to raise
IndexError from np.asarray(None).shape[0].

MEASURED on StataNow 19.5 (30 units x 14 periods, trunit(1) trperiod(8), no covariates):

    Stata  e(att) = -.9661512119     (method(best) and method(forward) agree)
    ours           = -.9661512018     difference 1.0e-8
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _panel() -> pd.DataFrame:
    rng = np.random.default_rng(4401)
    rows = []
    for unit in range(1, 31):
        for period in range(1, 15):
            x1 = rng.normal()
            y = 1 + 0.5 * x1 + unit * 0.01 + period * 0.02 + rng.normal()
            rows.append((unit, period, y, x1))
    return pd.DataFrame(rows, columns=["id", "t", "y", "x1"])


def test_predictors_none_means_no_covariates() -> None:
    """This used to raise IndexError: tuple index out of range."""

    frame = _panel()
    fitted = ws.Rcm(
        frame["y"], None, frame["id"], frame["t"], treated_unit=1, treatment_period=8
    ).fit()

    assert np.isfinite(float(fitted.att))


def test_the_att_matches_stata() -> None:
    frame = _panel()
    fitted = ws.Rcm(
        frame["y"], None, frame["id"], frame["t"], treated_unit=1, treatment_period=8
    ).fit()

    assert float(fitted.att) == pytest.approx(-0.9661512119, abs=1e-6)


def test_an_empty_predictor_frame_is_equivalent_to_none() -> None:
    """Both spell "no covariates", so they must not disagree."""

    frame = _panel()
    none_fit = ws.Rcm(
        frame["y"], None, frame["id"], frame["t"], treated_unit=1, treatment_period=8
    ).fit()
    empty_fit = ws.Rcm(
        frame["y"],
        frame[[]],
        frame["id"],
        frame["t"],
        treated_unit=1,
        treatment_period=8,
    ).fit()

    assert float(none_fit.att) == pytest.approx(float(empty_fit.att), abs=1e-10)
