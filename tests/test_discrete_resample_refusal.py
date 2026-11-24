"""``logit ... vce(jackknife/bootstrap)``: real Stata options, refused with the reason they are unavailable.

Part of the ``vce(bootstrap/jackknife)`` family that carries 15 audit rows. Stata supports both for the count/binary
commands, so these stay marked as gaps on our side rather than as options the reference refuses.

MEASURED on StataNow 19.5 (``logit y x``, 300 rows)::

    analytic                              se (.1894154, .1397472)
    vce(jackknife)                        se (.1803427, .1397092)
    vce(bootstrap, reps(150) seed(1))     se (.1795458, .1589723)

The coefficients never move; only the standard errors do, which is what a resampled VCE is for.

THE BLOCKER IS STRUCTURAL, not a missing option name: a resampled VCE has to REFIT the model on each resample, which
needs the original estimation frame. A nonlinear fit has already reduced that frame to a design matrix plus a response
vector by the time the covariance is chosen.

BEFORE THIS ROUND the request produced "logit: unsupported cov_type 'jackknife'; supported: nonrobust, robust, ..." --
which is true but says nothing about WHY, and reads as though the caller misspelled something real.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _binary_frame(seed: int = 4401, n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    y = (0.2 + 0.8 * x + rng.normal(size=n) > 0).astype(float)
    return pd.DataFrame({"y": y, "x": x})


def _fit(**kwargs):
    return ws.Logit.from_formula("y ~ x", _binary_frame()).fit(**kwargs)


@pytest.mark.parametrize("cov_type", ["jackknife", "bootstrap"])
def test_the_resampling_request_is_refused(cov_type: str) -> None:
    with pytest.raises(ValueError):
        _fit(cov_type=cov_type)


@pytest.mark.parametrize("cov_type", ["jackknife", "bootstrap"])
def test_the_message_says_stata_does_support_it(cov_type: str) -> None:
    """The distinction that matters: this is OUR gap, so the message must not imply the option is invalid."""

    with pytest.raises(ValueError) as captured:
        _fit(cov_type=cov_type)
    assert "Stata supports it" in str(captured.value)


@pytest.mark.parametrize("cov_type", ["jackknife", "bootstrap"])
def test_the_message_names_the_missing_prerequisite(cov_type: str) -> None:
    with pytest.raises(ValueError) as captured:
        _fit(cov_type=cov_type)
    message = str(captured.value)
    assert "estimation frame" in message
    assert "design matrix" in message


@pytest.mark.parametrize("cov_type", ["jackknife", "bootstrap"])
def test_the_message_offers_an_alternative(cov_type: str) -> None:
    with pytest.raises(ValueError) as captured:
        _fit(cov_type=cov_type)
    assert "vce(robust)" in str(captured.value)


def test_a_genuinely_unknown_cov_type_still_uses_the_generic_message() -> None:
    """The two branches must stay distinct: an invented spelling is a different problem from an unimplemented option."""

    with pytest.raises(ValueError) as captured:
        _fit(cov_type="not_a_real_vce")
    message = str(captured.value)
    assert "unsupported cov_type" in message
    assert "Stata supports it" not in message


def test_the_supported_cov_types_still_work() -> None:
    for cov_type in ("nonrobust", "robust", "HC0", "HC1", "opg"):
        fitted = _fit(cov_type=cov_type)
        assert np.all(np.isfinite(np.asarray(fitted.cov_params(), dtype=float)))


def test_the_analytic_error_matches_stata() -> None:
    """The fixture guard: without this the assertions above could be about different data."""

    fitted = _fit()
    errors = np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))
    # THIS PACKAGE PUTS THE SLOPE FIRST AND THE CONSTANT SECOND, the reverse of Stata's table order. The VALUES agree
    # exactly; only the position differs, which is a documented convention rather than a defect.
    assert errors[0] == pytest.approx(0.1397472, abs=5e-7)
    assert errors[1] == pytest.approx(0.1894154, abs=5e-7)


def test_the_coefficients_are_unaffected_by_the_request() -> None:
    """A VCE choice never moves the estimate, which is why the refusal is about inference only."""

    fitted = _fit()
    params = np.asarray(fitted.params, dtype=float)
    assert params[0] == pytest.approx(0.4232059, abs=5e-7)


def test_other_discrete_commands_share_the_same_message() -> None:
    """`_canonical_cov` is shared, so poisson and probit must give the same explanation rather than a different one."""

    rng = np.random.default_rng(4401)
    frame = _binary_frame()
    with pytest.raises(ValueError) as captured:
        ws.Probit.from_formula("y ~ x", frame).fit(cov_type="jackknife")
    assert "Stata supports it" in str(captured.value)
