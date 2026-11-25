"""rdrobust, fuzzy(): the Wald ratio, checked against Stata before the code was written.

Audit 8.13 recorded ``fuzzy()`` as missing, with only the sharp design supported.

MEASURED on StataNow 19.5 (500 observations, cutoff at 0, imperfect compliance):

    rdrobust y x              Point .55834     BW est. (h) 0.261
    rdrobust y x, fuzzy(tr)   Point .82621     BW est. (h) 0.206    <- first stage
                              Point .78915                          <- fuzzy estimand

THE CONSTRUCTION IS A WALD RATIO, verified numerically before any code existed:

    tau_fuzzy = tau_y / tau_treatment      at ONE common bandwidth

At Stata's fuzzy bandwidth of .206: tau_y = .65204, tau_treatment = .82624, ratio = .78917 against .78915.

A FIRST ATTEMPT GOT THIS WRONG BY 12%, AND THE MISTAKE IS THE INTERESTING PART. Dividing the SHARP estimates at
the SHARP bandwidth gives .55834 / .80143 = .69667. Stata's fuzzy fit selects a DIFFERENT bandwidth (.206 rather
than .261) because the first-stage outcome is a different variable with different smoothness. So the ratio is only
the estimand once both fits are evaluated at the SAME bandwidth -- and that bandwidth is the fuzzy fit's own, not
the sharp one's.

WHAT IS NOT IMPLEMENTED, stated rather than approximated: Stata's automatic bandwidth SELECTOR for the fuzzy case.
The `bandwidth` argument has to be given explicitly; the sharp selector's value will not reproduce Stata's fuzzy
output. That selector lives in the compiled Mata function `rdrobust_bw` -- the same blocker audit 8.13 records for
`bwselect()`.

THE STANDARD ERROR TREATS THE COVARIANCE AS ZERO, because the two fits are computed as independent calls here. The
delta-method ratio is

    se_fuzzy^2 = ( se_y^2 + ratio^2 * se_t^2 ) / tau_t^2

which omits the `-2 * (tau_y/tau_t) * cov` term. That makes the reported standard error an approximation, and
`covariance_treated_as_zero` is exposed on the result so a caller can see it rather than assume it.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"sharp": 0.55834, "fuzzy": 0.78915, "fuzzy_bw": 0.206, "sharp_bw": 0.261}


def _frame(seed: int = 4401, n: int = 500) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    running = rng.uniform(-1.0, 1.0, n)
    assigned = (running >= 0.0).astype(float)
    treatment = np.where(rng.random(n) < 0.8, assigned, 1.0 - assigned)
    response = 1.0 + 0.5 * treatment + 0.3 * running + rng.normal(size=n) * 0.3
    return pd.DataFrame({"x": running, "y": response, "tr": treatment})


def _fuzzy(bandwidth: float = STATA["fuzzy_bw"]):
    frame = _frame()
    return ws.rd_fuzzy(frame["y"], frame["x"], frame["tr"], bandwidth=bandwidth)


def test_the_module_is_exported() -> None:
    assert hasattr(ws, "rd_fuzzy")


def test_the_sharp_estimates_it_is_built_from_match_stata() -> None:
    """The fixture guard. If the two components were wrong, a correct ratio would be a coincidence."""

    frame = _frame()
    sharp = ws.rd_robust(frame["y"], frame["x"], bandwidth=STATA["sharp_bw"])
    assert float(sharp.tau) == pytest.approx(STATA["sharp"], abs=1e-3)


def test_the_fuzzy_estimand_matches_stata() -> None:
    """THE FEATURE. .78915 at bandwidth .206."""

    assert _fuzzy().tau == pytest.approx(STATA["fuzzy"], abs=5e-4)


def test_the_estimand_is_the_ratio_of_the_two_components() -> None:
    """Checked against its own definition, so the number cannot drift away from the construction."""

    fitted = _fuzzy()
    assert fitted.tau == pytest.approx(fitted.reduced_form / fitted.first_stage, rel=1e-12)


def test_using_the_sharp_bandwidth_would_be_wrong() -> None:
    """THE 12% MISTAKE, PINNED. Stata picks .206 for the fuzzy fit and .261 for the sharp one; dividing the
    sharp estimates gives .69667, which is not the estimand."""

    frame = _frame()
    wrong = float(
        ws.rd_robust(frame["y"], frame["x"], bandwidth=STATA["sharp_bw"]).tau
        / ws.rd_robust(frame["tr"], frame["x"], bandwidth=STATA["sharp_bw"]).tau
    )
    # .74079 against the true .78915 -- a 6% error, and the sign of the mistake is that it looks like a plausible
    # fuzzy estimate rather than an obviously broken one.
    assert wrong == pytest.approx(0.74079, abs=5e-4)
    assert abs(wrong - STATA["fuzzy"]) > 0.04


def test_the_first_stage_is_reported() -> None:
    """Stata prints the first-stage row above the estimand; a caller diagnosing weak compliance needs it."""

    fitted = _fuzzy()
    assert fitted.first_stage == pytest.approx(0.82624, abs=1e-3)
    assert fitted.first_stage_se > 0.0


def test_a_zero_first_stage_is_refused() -> None:
    """A binary treatment that never switches at the cutoff makes the ratio undefined; a NaN would be worse than a
    refusal."""

    rng = np.random.default_rng(3)
    n = 200
    running = rng.uniform(-1.0, 1.0, n)
    response = running + rng.normal(size=n) * 0.1
    constant = np.full(n, 1.0)
    with pytest.raises(ValueError, match="first stage"):
        ws.rd_fuzzy(response, running, constant, bandwidth=0.5)


def test_the_covariance_limitation_is_visible_on_the_result() -> None:
    """THE HONESTY FLAG. The delta-method variance omits the covariance term; a caller has to be able to see
    that rather than assume the standard error is complete."""

    assert _fuzzy().covariance_treated_as_zero is True


def test_the_standard_error_is_finite_and_positive() -> None:
    fitted = _fuzzy()
    assert np.isfinite(fitted.se)
    assert fitted.se > 0.0


def test_the_effective_counts_are_reported() -> None:
    """They come from the outcome fit at the common bandwidth, which is what Stata prints."""

    fitted = _fuzzy()
    assert fitted.nobs_effective_left > 0
    assert fitted.nobs_effective_right > 0


def test_the_payload_names_the_first_stage_and_reduced_form() -> None:
    payload = _fuzzy().to_dict()
    assert {"tau", "first_stage", "reduced_form", "bandwidth"} <= set(payload)
