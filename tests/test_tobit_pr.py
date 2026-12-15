"""Tobit interval predictions on the underlying normal outcome.

The prediction endpoints are independent of the limits used for fitting.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame(n: int = 400, seed: int = 5500):
    rng = np.random.default_rng(seed)
    covariate = rng.normal(size=n)
    latent = 1.0 + 0.8 * covariate + rng.normal(size=n)
    return pd.DataFrame({"y": np.clip(latent, 0.0, None), "x": covariate})


@pytest.fixture(scope="module")
def tobit_fit():
    return ws.Tobit.from_formula("y ~ x", _frame(), lower=0).fit()


# ------------------------------------------------------------- the registration
def test_pr_is_registered_for_tobit() -> None:
    from westata.postestimation.predict import supported_types

    assert "pr" in supported_types("tobit")


def test_margins_accepts_pr_after_tobit(tobit_fit) -> None:
    """``tobit.ado:145-148`` blesses ``Pr(passthru)``; ``margins`` must honour that.

    This is the assertion that would have failed before round 226.
    """

    assert tobit_fit.margins(dydx=["x"], predict_kind="pr") is not None


# ------------------------------------------------------------------ the values
def test_the_unbounded_interval_is_certainty(tobit_fit) -> None:
    """``Pr(-inf < y < inf) = 1`` for any proper distribution."""

    probability = np.asarray(tobit_fit.predict(kind="pr"), dtype=float)

    assert np.allclose(probability, 1.0)


@pytest.mark.parametrize(
    "lower,upper", [(-1.0, 2.0), (0.0, 1.0), (-2.0, -0.5), (1.5, 3.0)]
)
def test_the_probability_is_a_probability(tobit_fit, lower: float, upper: float) -> None:
    probability = np.asarray(
        tobit_fit.predict(kind="pr", lower=lower, upper=upper), dtype=float
    )

    assert np.all(probability >= 0.0)
    assert np.all(probability <= 1.0)
    assert np.all(np.isfinite(probability))


def test_a_wider_interval_is_more_likely(tobit_fit) -> None:
    """Nesting in the set sense must give a larger probability, observation by
    observation -- a formula using the wrong tail would break it."""

    wide = np.asarray(tobit_fit.predict(kind="pr", lower=-2.0, upper=2.0), dtype=float)
    narrow = np.asarray(tobit_fit.predict(kind="pr", lower=-1.0, upper=1.0), dtype=float)

    assert np.all(wide >= narrow - 1e-12)


def test_a_degenerate_interval_has_almost_no_mass(tobit_fit) -> None:
    """``Pr(c < y < c) = 0`` when c is not a censoring limit."""

    probability = np.asarray(
        tobit_fit.predict(kind="pr", lower=0.7, upper=0.7), dtype=float
    )

    assert np.allclose(probability, 0.0, atol=1e-12)


@pytest.mark.parametrize(
    "limits,interval,expected",
    [
        ((17, None), (15, None), [0.969497654468211, 22.35308026903289, 22.12879407394387]),
        ((17, None), (None, 17), [0.08938761076244953, 15.24940395156936, 16.8435184018206]),
        ((None, 25), (25, None), [0.09584646680335278, 26.0412868237377, 25.099803662984147]),
        ((17, 25), (None, 17), [0.024657098762681292, 15.996426082373963, 16.975254778797446]),
        ((17, 25), (15, None), [0.9967109577176843, 22.25756750186598, 22.233697055485585]),
        ((17, 25), (10, 30), [0.9982456790730878, 22.216075052543452, 22.229687594874555]),
    ],
)
def test_stata_prediction_interval_independent_of_fit_limits(limits, interval, expected):
    """StataNow 19.5 MP, sysuse auto, tobit mpg weight foreign.

    First row of predict double, with tolerance(1e-12) ltolerance(1e-14)
    nrtolerance(1e-12) on the fit.
    """
    frame = pd.read_stata(Path(__file__).parent / "data" / "auto.dta", convert_categoricals=False)
    fit = ws.Tobit.from_formula(
        "mpg ~ weight + foreign", frame, lower=limits[0], upper=limits[1]
    ).fit(tol=1e-12)
    actual = [
        np.asarray(fit.predict(kind=k, lower=interval[0], upper=interval[1]))[0]
        for k in ("pr", "e", "ystar")
    ]
    np.testing.assert_allclose(actual, expected, rtol=1e-9, atol=0)


def test_interval_probability_retains_right_tail(tobit_fit):
    from scipy.special import ndtr

    xb = np.asarray(tobit_fit.predict(kind="xb"))[0]
    sigma = np.sqrt(np.asarray(tobit_fit.params)[-1])
    prob = tobit_fit.predict(kind="pr", lower=xb + 9 * sigma, upper=xb + 10 * sigma)
    assert np.asarray(prob)[0] == pytest.approx(ndtr(-9) - ndtr(-10), rel=1e-12, abs=0)


def test_pr_and_ystar_are_different_quantities(tobit_fit) -> None:
    """``pr`` is a PROBABILITY; ``ystar`` is an EXPECTATION of a censored variable.

    Guard: if one were implemented by calling the other, this would fail.
    """

    probability = np.asarray(
        tobit_fit.predict(kind="pr", lower=0.0, upper=3.0), dtype=float
    )
    expectation = np.asarray(
        tobit_fit.predict(kind="ystar", lower=0.0, upper=3.0), dtype=float
    )

    assert not np.allclose(probability, expectation, rtol=1e-6)
    # The probability is bounded by 1; the expectation is on the outcome's scale.
    assert np.all(probability <= 1.0)
    assert np.any(expectation > 1.0)


# ------------------------------------------------------------ nothing regressed
def test_e_and_ystar_still_work(tobit_fit) -> None:
    """The dispatch was reorganised, so the two pre-existing types are re-checked."""

    assert np.asarray(tobit_fit.predict(kind="e", lower=0, upper=2)).shape == (
        len(tobit_fit.model_data),
    )
    assert np.asarray(tobit_fit.predict(kind="ystar", lower=0, upper=2)).shape == (
        len(tobit_fit.model_data),
    )


def test_the_registration_lists_all_six_statistics() -> None:
    """``tobit_postestimation.sthlp:88-95``: xb, stdp, stdf, e, ystar, pr."""

    from westata.postestimation.predict import supported_types

    offered = set(supported_types("tobit"))

    assert {"xb", "stdp", "stdf", "e", "ystar", "pr"} <= offered

@pytest.mark.parametrize("lower,upper,probability", [
    (17, None, 0.9106123892852513),
    (None, 25, 0.9892949987773385),
    (17, 25, 0.9753429283634483),
])
def test_tobit_default_stata_probability(lower, upper, probability):
    '''StataNow 19.5, first row of predict double p, pr(17,.) after default fitting.'''
    frame = pd.read_stata(Path(__file__).parent / "data" / "auto.dta", convert_categoricals=False)
    result = ws.Tobit.from_formula(
        "mpg ~ weight + foreign", frame, lower=lower, upper=upper
    ).fit()
    assert np.asarray(result.predict(kind="pr", lower=17))[0] == pytest.approx(probability, abs=1e-12)
