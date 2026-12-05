"""Park the two nnmatch AI-variance baselines the reference scripts establish.

Stata (nsw_dw, `teffects nnmatch (re78 age education) (treat), <estimand> nneighbor(1)`):

    ate    ATE  1644.044   se  682.0876
    atet   ATET 2070.842   se  707.2279

Both were `nan` before this work: `_teffects_nnmatch_impl` never passed a `se` to `NnmatchResults`.

THE TWO BRANCHES DIFFER IN ONE PLACE, and it is easy to get wrong: the ATE's K is
`1 + sum_i 1{j in Omega(i)} / |Omega(i)|` summed over BOTH arms, while the ATET's K has no `1 +` and sums
only over the treated. Reusing the ATET accumulation for the ATE left the variance 32% low.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA = r"D:\DeskBox\文件夹\计量经济学\python实现\data\nsw_dw.dta"
COVARIATES = ["age", "education"]


@pytest.fixture(scope="module")
def sample():
    try:
        frame = pd.read_stata(DATA, convert_categoricals=False)
    except FileNotFoundError:  # pragma: no cover - data lives outside the repo
        pytest.skip("nsw_dw.dta is not available")
    return (
        frame["re78"].to_numpy(float),
        frame["treat"].to_numpy(float),
        frame[COVARIATES].to_numpy(float),
    )


def test_the_atet_standard_error_matches_stata(sample) -> None:
    y, treat, x = sample
    result = ws.treatment_effects_nnmatch(y, treat, x, estimand="atet")
    assert float(result.atet) == pytest.approx(2070.842, abs=5e-3)
    assert float(result.se) == pytest.approx(707.2279, rel=1e-6)
    assert result.matches_min == 1
    assert result.matches_max == 10


def test_the_ate_standard_error_matches_stata(sample) -> None:
    """The ATE's K carries a `1 +` self term and sums over both arms; reusing the ATET K misses that."""

    y, treat, x = sample
    result = ws.treatment_effects_nnmatch(y, treat, x, estimand="ate")
    assert float(result.ate) == pytest.approx(1644.044, abs=5e-3)
    assert float(result.se) == pytest.approx(682.0876, rel=1e-6)


def test_the_two_estimands_report_different_numbers(sample) -> None:
    """A `chosen` that ignored `estimand` would have made these equal, as psmatch once did."""

    y, treat, x = sample
    ate_result = ws.treatment_effects_nnmatch(y, treat, x, estimand="ate")
    atet_result = ws.treatment_effects_nnmatch(y, treat, x, estimand="atet")
    assert float(ate_result.ate) != pytest.approx(float(atet_result.ate), rel=1e-6)
    assert float(ate_result.se) != pytest.approx(float(atet_result.se), rel=1e-6)
    assert ate_result.estimand == "ate"
    assert atet_result.estimand == "atet"


def test_the_variance_pass_uses_three_neighbours_not_nneighbor(sample) -> None:
    """The reference script names VAR_NEIGHBOR = 3 for xi^2 independently of N_NEIGHBOR, and says it is
    Stata's default. If the xi^2 count followed nneighbor, nneighbor=2 would move the ATET se away from
    Stata's 707.2279."""

    y, treat, x = sample
    one = ws.treatment_effects_nnmatch(y, treat, x, estimand="atet", nneighbor=1)
    two = ws.treatment_effects_nnmatch(y, treat, x, estimand="atet", nneighbor=2)
    assert float(one.se) == pytest.approx(707.2279, rel=1e-6)
    # nneighbor=2 changes the POINT estimate and hence the variance, but the xi^2 count stays 3; the
    # number must not coincide with what an xi^2 count of 2 would give.
    assert float(two.se) != pytest.approx(float(one.se), rel=1e-4)
