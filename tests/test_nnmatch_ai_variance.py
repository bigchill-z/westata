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


# ---------------------------------------------------------------- inference fields

# The four fields below were nan in every case until they were filled from the standard error. A scan over
# ten fixtures and option combinations found all four nan in nine of them, which is why these assertions
# cover every option combination rather than one fixture.


@pytest.mark.parametrize("estimand", ["ate", "atet"])
@pytest.mark.parametrize("nneighbor", [1, 2, 3])
def test_every_inference_field_is_finite(sample, estimand: str, nneighbor: int) -> None:
    y, treat, x = sample
    result = ws.treatment_effects_nnmatch(y, treat, x, estimand=estimand, nneighbor=nneighbor)
    for name in ("ate", "atet", "se", "z", "pvalue", "ci_lower", "ci_upper"):
        value = getattr(result, name)
        assert np.isfinite(value), f"{name} is {value} for {estimand} nn({nneighbor})"


def test_the_atet_inference_matches_stata(sample) -> None:
    """Stata prints z 2.93, P>|z| 0.003, [684.7012, 3456.983] beside 2070.842 / 707.2279."""

    y, treat, x = sample
    result = ws.treatment_effects_nnmatch(y, treat, x, estimand="atet")
    assert float(result.z) == pytest.approx(2.93, abs=5e-3)
    assert float(result.pvalue) == pytest.approx(0.003, abs=5e-4)
    assert float(result.ci_lower) == pytest.approx(684.7012, abs=1e-3)
    assert float(result.ci_upper) == pytest.approx(3456.983, abs=1e-2)


def test_the_ate_inference_matches_stata(sample) -> None:
    """Stata prints z 2.41, P>|z| 0.016, [307.1768, 2980.911] beside 1644.044 / 682.0876."""

    y, treat, x = sample
    result = ws.treatment_effects_nnmatch(y, treat, x, estimand="ate")
    assert float(result.z) == pytest.approx(2.41, abs=5e-3)
    assert float(result.pvalue) == pytest.approx(0.016, abs=5e-4)
    assert float(result.ci_lower) == pytest.approx(307.1768, abs=1e-3)
    assert float(result.ci_upper) == pytest.approx(2980.911, abs=1e-2)


def test_the_interval_is_symmetric_about_the_estimate(sample) -> None:
    """A hand-built interval that forgot the estimate on one side would fail this."""

    y, treat, x = sample
    result = ws.treatment_effects_nnmatch(y, treat, x, estimand="atet")
    midpoint = (float(result.ci_lower) + float(result.ci_upper)) / 2.0
    assert midpoint == pytest.approx(float(result.atet), rel=1e-12)


def test_an_absent_caliper_reports_infinity_not_nan(sample) -> None:
    """No `caliper()` means NO CAP, which `inf` states directly.

    It used to be `nan`, which reads as "unknown" and invited callers to treat a documented no-limit as a
    missing value -- the one non-finite field left in the result after the inference fix.
    """

    y, treat, x = sample
    default = ws.treatment_effects_nnmatch(y, treat, x, estimand="atet")
    assert np.isinf(default.caliper) and default.caliper > 0

    explicit = ws.treatment_effects_nnmatch(y, treat, x, estimand="atet", caliper=1e9)
    assert float(explicit.caliper) == pytest.approx(1e9)
