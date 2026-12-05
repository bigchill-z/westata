"""Tests for the psmatch reporting / control options added after the three-estimand work.

Each assertion corresponds to a Stata behaviour measured on StataNow 19.5:

  level(#)               normal quantile qnorm((1+level/100)/2)
  noci / nopvalues       display switches, each independent
  control()/tlevel()     any two levels; LOWER is the control by default
  pstolerance()/osample  flag counts measured at 0.20/0.25/0.30/0.40
  generate(stub)         matched observation numbers, 185/185 min-distance controls on nsw_dw
"""

from __future__ import annotations

import pathlib

import numpy as np
import pandas as pd
import pytest
from scipy import stats

import westata as ws

DATA = r"D:\myCodeProject\test_westata\data\nsw_dw.dta"
COV = ["age", "education", "black", "hispanic", "married", "nodegree", "re74", "re75"]

needs_nsw = pytest.mark.skipif(
    not pathlib.Path(DATA).exists(), reason="nsw_dw.dta is not available"
)


@pytest.fixture(scope="module")
def nsw():
    frame = pd.read_stata(DATA, convert_categoricals=False)
    return (
        frame["re78"].to_numpy(float),
        frame["treat"].to_numpy(float),
        frame[COV].to_numpy(float),
    )


@needs_nsw
@pytest.mark.parametrize("level", [0.90, 0.95, 0.99])
def test_level_controls_the_interval(nsw, level: float) -> None:
    """`level` is a FRACTION per the house convention (R3.3); Stata's `level(95)` is 0.95 here."""
    y, d, x = nsw
    result = ws.teffects_psmatch(
        y, d, x, estimand="atet", psm_adjustment=True, level=level
    )
    critical = float(stats.norm.ppf(0.5 + 0.5 * level))
    point = float(result.atet)
    se = float(result.se)
    assert result.ci_lower == pytest.approx(point - critical * se, rel=0, abs=1e-6)
    assert result.ci_upper == pytest.approx(point + critical * se, rel=0, abs=1e-6)
    assert result.level == level


@needs_nsw
def test_noci_and_nopvalues_are_independent(nsw) -> None:
    y, d, x = nsw
    base = ws.teffects_psmatch(y, d, x, estimand="atet", psm_adjustment=True)
    assert np.isfinite(base.ci_lower) and np.isfinite(base.pvalue)

    no_ci = ws.teffects_psmatch(
        y, d, x, estimand="atet", psm_adjustment=True, noci=True
    )
    assert np.isnan(no_ci.ci_lower) and np.isnan(no_ci.ci_upper)
    assert np.isfinite(no_ci.pvalue)

    no_p = ws.teffects_psmatch(
        y, d, x, estimand="atet", psm_adjustment=True, nopvalues=True
    )
    assert np.isnan(no_p.pvalue)
    assert np.isfinite(no_p.ci_lower)


@needs_nsw
def test_a_faithful_recode_reproduces_and_a_swap_mirrors(nsw) -> None:
    y, d, x = nsw
    base = ws.teffects_psmatch(y, d, x, estimand="atet")

    faithful = ws.teffects_psmatch(y, np.where(d > 0, 2.0, 1.0), x, estimand="atet")
    assert float(faithful.atet) == pytest.approx(float(base.atet), rel=1e-12)

    swapped = ws.teffects_psmatch(y, np.where(d > 0, 1.0, 2.0), x, estimand="atet")
    atc = ws.teffects_psmatch(y, d, x, estimand="atc")
    assert float(swapped.atet) == pytest.approx(-float(atc.atc), rel=1e-12)


@needs_nsw
@pytest.mark.parametrize(
    ("tolerance", "atet", "ate", "atc"),
    [
        (0.20, 0, 1, 1),
        (0.25, 0, 20, 20),
        (0.30, 0, 36, 36),
        (0.40, 19, 268, 249),
    ],
)
def test_overlap_counts_match_stata(nsw, tolerance, atet, ate, atc) -> None:
    """Stata flags: ate = (p < tol) | (p > 1-tol); atc = (p < tol); atet = (p > 1-tol)."""
    y, d, x = nsw
    for estimand, expected in (("atet", atet), ("ate", ate), ("atc", atc)):
        result = ws.teffects_psmatch(
            y, d, x, estimand=estimand, pstolerance=tolerance
        )
        got = (
            0
            if result.overlap_violations is None
            else int(np.sum(result.overlap_violations))
        )
        assert got == expected, f"{estimand} at {tolerance}"


@needs_nsw
def test_generate_reports_matched_observation_numbers(nsw) -> None:
    y, d, x = nsw
    result = ws.teffects_psmatch(y, d, x, estimand="atet", generate="m_")
    ids = result.matched_ids
    assert ids is not None
    assert ids.shape[1] == 8  # matches Stata's _m1.._m8 on this dataset
    assert ids.dtype == np.int64
    assert np.all((ids == 0) | ((ids >= 1) & (ids <= y.size)))

    # Every treated row's first id must be a control at the minimum score distance. Stata's _m1
    # satisfied this for all 185 treated rows.
    treated = np.flatnonzero(d == 1.0)
    controls = np.flatnonzero(d == 0.0)
    from westata.estimators.discrete import Logit

    z = np.column_stack([np.ones(y.size), x])
    p = np.asarray(Logit(d, z).fit().predict(), dtype=float)
    for row in treated:
        chosen = int(ids[row, 0]) - 1
        assert chosen in set(controls.tolist())
        assert abs(p[chosen] - p[row]) <= np.abs(p[controls] - p[row]).min() + 1e-9


@needs_nsw
def test_an_invalid_generate_stub_is_refused(nsw) -> None:
    y, d, x = nsw
    with pytest.raises(Exception):
        ws.treatment_effects_psmatch(y, d, x, estimand="atet", generate="1bad")
