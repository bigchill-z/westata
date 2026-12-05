"""Tests for the propensity-score output: Stata's `predict newvar, ps tlevel(1)`."""

from __future__ import annotations

import pathlib

import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA = r"D:\DeskBox\文件夹\计量经济学\python实现\data\nsw_dw.dta"
COV = ["age", "education", "black", "hispanic", "married", "nodegree", "re74", "re75"]

needs_nsw = pytest.mark.skipif(
    not pathlib.Path(DATA).exists(), reason="nsw_dw.dta is not available"
)

# StataNow 19.5, `atet nn(4) gen(match)` then `predict pscore, ps tlevel(1)`:
#   mean .4157303  sd .0959605  min .1948272
STATA_MEAN = 0.4157303371
STATA_SD = 0.0959604571
STATA_MIN = 0.1948271579


@pytest.fixture(scope="module")
def result():
    frame = pd.read_stata(DATA, convert_categoricals=False)
    return ws.teffects_psmatch(
        frame["re78"].to_numpy(float),
        frame["treat"].to_numpy(float),
        frame[COV].to_numpy(float),
        estimand="atet",
        nneighbor=4,
        generate="match",
    )


@needs_nsw
def test_propensity_score_matches_stata(result) -> None:
    score = np.asarray(result.propensity_score, dtype=float)
    assert score.size == 445
    assert score.mean() == pytest.approx(STATA_MEAN, rel=1e-8)
    assert score.std(ddof=1) == pytest.approx(STATA_SD, rel=1e-8)
    assert score.min() == pytest.approx(STATA_MIN, rel=1e-8)
    assert np.all((score > 0.0) & (score < 1.0))


@needs_nsw
def test_predict_ps_tlevel_1(result) -> None:
    via_predict = result.predict("ps", tlevel=1)
    assert np.array_equal(via_predict, np.asarray(result.propensity_score))
    assert np.array_equal(result.predict(), via_predict)  # Stata's bare default


@needs_nsw
@pytest.mark.parametrize(
    ("what", "tlevel"),
    [("xb", None), ("ps", 0), ("ps", 2.0)],
)
def test_predict_refuses_what_teffects_does_not_offer(result, what, tlevel) -> None:
    with pytest.raises(Exception):
        result.predict(what, tlevel=tlevel)


@needs_nsw
def test_predict_did_not_shadow_the_statistic_property(result) -> None:
    """`statistic` is a @property alias of the point estimate; adding `predict` must not break it."""
    assert isinstance(type(result).statistic, property)
    assert float(result.statistic) == pytest.approx(float(result.ate))


@needs_nsw
def test_the_score_is_the_treatment_model_probability(result) -> None:
    """It must equal P(treat = 1) from the logit, not the index or a rank."""
    import statsmodels.api as sm

    frame = pd.read_stata(DATA, convert_categoricals=False)
    d = frame["treat"].to_numpy(float)
    design = sm.add_constant(frame[COV].to_numpy(float), has_constant="add")
    expected = np.asarray(
        sm.Logit(d, design).fit(disp=False, maxiter=300).predict(design), dtype=float
    )
    assert np.allclose(np.asarray(result.propensity_score), expected, rtol=1e-9, atol=1e-12)
