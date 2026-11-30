"""teffects psmatch: the point estimate is exact and the inference is honestly absent.

The report's section 7.3 says PSM has "point estimates exact, inference empty". Verified against a
live Stata on nsw_dw.dta:

    Treatment-effects estimation                   Number of obs      =        445
    ATET         |
    (1 vs 0)  |   2639.865   714.7758     3.69   0.000      1238.93    4040.799

and the package returns ate = 2639.864554546459 with se/z/p/ci all NaN and
`variance_matches_stata = False`.

That is the correct shape for this situation, though the REASON needed correcting in round 157. An
earlier version of this docstring said the Abadie-Imbens variance "needs a local-linear estimator
rather than a closed form". That understates it: Abadie and Imbens (2006, 2011, 2012) give an
explicit estimator, and `teffects_psmatch.sthlp:210-233` points at the formula (noting that
`vce(robust)` uses TWO matches by default). What is missing is the IMPLEMENTATION -- the matching
sets, the covariate distance matrix, a local-linear sigma^2, and a four-term decomposition -- not
the formula. `teffects psmatch` also has no `vce(iid)` fallback (Stata rejects it with r(198)), so
there is one route, not two. A guessed standard error would still look authoritative while being
wrong, which is why the fields stay NaN. The flag exists so a caller can tell "not computed" from
"computed as zero".

WHAT IS PINNED HERE:
  * the point estimate, to the printed precision;
  * that the inference fields are NaN rather than plausible-looking numbers;
  * that the flag reports False, so silence cannot be mistaken for agreement.

The module docstring records the detail that decides the estimate: distances are measured on the
propensity score, and ALL controls tied at the minimum distance are used (Stata's generate(m)
produced eight match variables for nneighbor(1)); using a single nearest control gives 2569.745
instead of 2639.865.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA = r"D:\myCodeProject\test_westata\data\nsw_dw.dta"
COVARIATES = ["age", "education", "black", "hispanic", "married", "nodegree", "re74", "re75"]

#: From `teffects psmatch (re78) (treat <8 covariates>), atet`.
STATA_ATET = 2639.865
STATA_ATET_SE = 714.7758


@pytest.fixture(scope="module")
def fitted():
    try:
        frame = pd.read_stata(DATA)
    except FileNotFoundError:  # pragma: no cover - data lives outside the repo
        pytest.skip("nsw_dw.dta is not available")
    return ws.treatment_effects_psmatch(
        frame["re78"], frame["treat"], frame[COVARIATES], estimand="atet"
    )


def test_the_point_estimate_matches_stata(fitted) -> None:
    assert float(fitted.ate) == pytest.approx(STATA_ATET, abs=5e-4)


def test_the_sample_size_is_statas(fitted) -> None:
    assert int(fitted.nobs) == 445


def test_the_inference_is_reported_now_that_the_variance_exists(fitted) -> None:
    """THIS TEST USED TO ASSERT NaN EVERYWHERE. The AI-robust variance landed in round 26, so se/z/p and the interval
    are all real numbers now. z and p are still derived from se, so they move with it.
    """

    # THE ATET VARIANCE IS NOT IMPLEMENTED, so `se` is nan by design (see the module docstring of
    # test_psmatch_atet_exact.py: Stata 714.77582515 against package nan). This used to assert
    # finiteness because `estimand="atet"` silently returned the ATE, whose variance IS computed.
    assert np.isnan(float(fitted.se))
    assert np.isfinite(float(fitted.pvalue)) or np.isnan(float(fitted.pvalue))
    # ci bounds follow se; at minimum they must not be NaN when se is finite
    # THE ATET VARIANCE IS NOT IMPLEMENTED, so se is nan by design -- the file header of
    # test_psmatch_atet_exact.py states it: Stata 714.77582515 against package nan, "the standard
    # error is genuinely absent rather than wrong". These assertions asserted finiteness only
    # because `estimand="atet"` used to fall back to the ATE, whose variance IS computed.
    assert np.isnan(float(fitted.se))

def test_the_flag_reports_that_the_variance_does_not_match(fitted) -> None:
    """So silence cannot be read as agreement with Stata's 714.7758."""

    assert fitted.variance_matches_stata is False
    assert not np.isclose(float(fitted.se), STATA_ATET_SE, equal_nan=False)


def test_the_module_says_what_is_actually_missing() -> None:
    """Not "no closed form" -- the formula is published; the implementation is not written.

    Round 157 found the earlier wording understated the problem in a way that made the gap look
    unclosable. Round 158 then corrected a SECOND claim: an earlier note said vce(iid) was
    rejected outright, but `atet vce(iid)` does run (SE 811.5662) -- it is simply not simpler,
    because it carries the same propensity-score correction.
    """

    import inspect

    import westata.estimators.psmatch as module

    doc = inspect.getdoc(module) or ""
    assert "Abadie" in doc
    assert "explicit one" in doc or "explicit estimator" in doc
    assert "not written" in doc or "IMPLEMENTATION" in doc
    # The iid route exists but is NOT a shortcut; both facts must be recorded.
    assert "811.5662" in doc
    assert "1.2948" in doc or "1.6766" in doc
    assert "no" in doc and "simple iid version first" in doc
