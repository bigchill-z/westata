"""Accuracy of the observed-information covariance for ``truncreg`` / ``intreg``.

Why this file exists
--------------------
``_SelfLikelihoodModel.hessian`` used to second-difference the TOTAL
log-likelihood.  That is a second difference of a quantity that is itself a sum
of ``n`` terms, so the two halves of the difference agree to about ten digits and
the result carries only the remaining ones.  At the reported optimum the damage
was not cosmetic:

    truncreg price mpg weight, ll(0)     se(mpg)   99.389461  vs Stata  98.747050
                                         se(weight) 0.714660  vs         0.710726
                                         se(_cons) 4072.533114 vs      4045.630000

-- 0.55% to 0.67% too large, each by a DIFFERENT ratio, so no scaling factor
could have repaired it.  Re-running the SAME finite-difference formula with
steps 1e-6 / 1e-5 / 1e-4 moved those standard errors by 0.28% / 0.003% /
0.00003%: the gap was numerical noise, not a structural difference from Stata.

The fix is the one the repository's shared ``numerical_hessian`` already
supports through its ``gradient=`` argument: differentiate the CLOSED-FORM score
instead.  A first difference of the score has no large cancelled terms, so the
same step reproduces Stata to ~4e-07.

These tests pin the two things that could silently break it:

* the closed-form score is right (compared against a central difference of the
  likelihood itself, on standardised data where that comparison is trustworthy);
* the resulting covariance is STABLE across differencing steps and close to
  Stata's published numbers -- the property the old code did not have.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from westata.estimators.limited import IntervalRegress, TruncatedRegress
from westata.estimators.least_squares import numerical_hessian


@pytest.mark.parametrize("cov_type", ["oim", "robust", "opg"])
@pytest.mark.parametrize("interval", [False, True])
def test_limited_inference_is_invariant_to_predictor_units(interval, cov_type):
    x1, x2, error = np.random.default_rng(2024).normal(size=(3, 500))
    y = 1 + 0.8 * x1 - 0.5 * x2 + error
    data = pd.DataFrame(dict(y=y, x1=x1, x2=x2, lo=np.floor(y), hi=np.floor(y) + 1))

    def fit(factor):
        frame = data.assign(x1=x1 * factor)
        if interval:
            model = IntervalRegress.from_formula("lo hi ~ x1 + x2", frame)
        else:
            model = TruncatedRegress.from_formula("y ~ x1 + x2", frame, lower=0., upper=2.)
        return model.fit(cov_type=cov_type)

    baseline = fit(1.)
    if not interval and cov_type == "oim":
        # Gaussian quadrature over [0, 2] using the first four moments of
        # the conditional response to compute the information at the MLE.
        np.testing.assert_allclose(baseline.bse, [
            0.14090706252890312, 0.38615415016716187, 0.2560622507671789, 0.2726888690868757,
        ], rtol=1e-8, atol=0)
    for factor in (1e5, 1e-5):
        result = fit(factor)
        units = np.array([1., factor, 1., 1.])
        np.testing.assert_allclose(result.params * units, baseline.params, rtol=1e-8, atol=1e-10)
        np.testing.assert_allclose(result.bse * units, baseline.bse, rtol=1e-8, atol=0)
        restored = np.asarray(result.cov_params()) * np.outer(units, units)
        np.testing.assert_allclose(restored, baseline.cov_params(), rtol=1e-8, atol=1e-10)

#: StataNow 19.5 output for ``truncreg price mpg weight, ll(0)`` on auto.csv
#: (N = 74 after the 74 observations at price <= 0 are truncated).
STATA_TRUNCREG = {
    "coef": {"_cons": 1867.792650, "mpg": -65.920310, "weight": 1.839525},
    "se": {"_cons": 4045.630000, "mpg": 98.747050, "weight": 0.710726, "/sigma": 247.036400},
}

#: StataNow 19.5 output for ``intreg lo hi mpg weight`` with lo = 0.9*price,
#: hi = 1.1*price.
STATA_INTREG = {
    "se": {
        "_cons": 3402.594,
        "mpg": 81.35017,
        "weight": 0.608151,
        "/lnsigma": 0.0866806,
    },
}


@pytest.fixture(scope="module")
def auto() -> pd.DataFrame:
    """The repository's ``docs/data/auto.csv`` with the reference columns."""

    frame = pd.read_csv("docs/data/auto.csv")
    return frame


def _design(frame: pd.DataFrame) -> np.ndarray:
    """Constant, ``mpg`` and ``weight`` -- the design every Stata number uses."""

    return np.column_stack(
        [
            np.ones(len(frame)),
            frame["mpg"].to_numpy(dtype=float),
            frame["weight"].to_numpy(dtype=float),
        ]
    )


def _central_difference_of_loglike(model, exog, endog, theta, step: float = 1e-5):
    """Numerical gradient of the total log-likelihood (the independent check)."""

    theta = np.asarray(theta, dtype=float)
    gradient = np.empty(theta.size)
    for index in range(theta.size):
        increment = step * max(abs(theta[index]), 1.0)
        bump = np.zeros(theta.size)
        bump[index] = increment
        gradient[index] = (
            float(np.sum(model._loglike_with(exog, endog, theta + bump)))
            - float(np.sum(model._loglike_with(exog, endog, theta - bump)))
        ) / (2.0 * increment)
    return gradient


def _log_scale_theta(result) -> np.ndarray:
    """Back out ``[beta..., ln sigma]`` from a reported ``truncreg`` result."""

    reported = np.asarray(result.params, dtype=float)
    return np.concatenate([reported[:-1], [float(np.log(reported[-1]))]])


def _standardised(frame: pd.DataFrame, values: np.ndarray) -> np.ndarray:
    return (values - float(np.mean(values))) / float(np.std(values))


@pytest.fixture(scope="module")
def truncreg_fit(auto: pd.DataFrame):
    model = TruncatedRegress(
        auto["price"].to_numpy(dtype=float),
        _design(auto),
        lower=0.0,
        param_names=["_cons", "mpg", "weight"],
    )
    return model, model.fit()


@pytest.fixture(scope="module")
def intreg_fit(auto: pd.DataFrame):
    price = auto["price"].to_numpy(dtype=float)
    model = IntervalRegress(0.9 * price, 1.1 * price, _design(auto), param_names=["_cons", "mpg", "weight"])
    return model, model.fit()


# --------------------------------------------------------------- the score
def test_truncreg_score_matches_a_numerical_gradient(auto):
    """``truncreg``'s closed-form score must equal ``d loglike / d theta``.

    Evaluated on a STANDARDISED design at a point away from the optimum: at the
    optimum both sides are zero, so a sign error (which is the realistic bug --
    it swaps only the truncation correction) would compare equal.
    """

    standardised = _standardised(auto, auto["price"].to_numpy(dtype=float))
    design = np.column_stack(
        [
            np.ones(len(auto)),
            _standardised(auto, auto["mpg"].to_numpy(dtype=float)),
            _standardised(auto, auto["weight"].to_numpy(dtype=float)),
        ]
    )
    model = TruncatedRegress(
        standardised,
        design,
        lower=float(standardised.min() - 0.1),
        param_names=["_cons", "mpg", "weight"],
    )

    for theta in (
        np.array([0.2, -0.1, 0.3, 0.4]),
        np.array([-0.2, 0.2, -0.15, 0.6]),
    ):
        analytic = model._score_obs(theta)
        numerical = _central_difference_of_loglike(
            model, design, standardised, theta
        )
        assert analytic == pytest.approx(numerical, rel=1e-6, abs=1e-6), (
            "the closed-form score disagrees with a central difference of the "
            "likelihood; a sign or factor error here corrupts every standard "
            "error without moving the point estimates"
        )


def test_intreg_score_matches_a_numerical_gradient(auto):
    """Same check for ``intreg``, whose likelihood carries ``+log M``.

    The opposite mass sign to ``truncreg`` is exactly what this test exists to
    catch: the two share ``_closed_form_score`` and differ only in ``mass_sign``.
    """

    price = auto["price"].to_numpy(dtype=float)
    # Both bounds go through ONE affine transform, so ``lower <= upper`` is
    # preserved; standardising them separately (a shared mistake) inverts some
    # intervals and the model rejects the data.
    location = float(np.mean(price))
    spread = float(np.std(price))
    lower = (0.9 * price - location) / spread
    upper = (1.1 * price - location) / spread
    design = np.column_stack(
        [
            np.ones(len(auto)),
            _standardised(auto, auto["mpg"].to_numpy(dtype=float)),
            _standardised(auto, auto["weight"].to_numpy(dtype=float)),
        ]
    )
    model = IntervalRegress(lower, upper, design, param_names=["_cons", "mpg", "weight"])

    for theta in (
        np.array([0.2, -0.1, 0.3, 0.4]),
        np.array([-0.2, 0.2, -0.15, 0.6]),
    ):
        analytic = model._score_obs(theta)
        numerical = _central_difference_of_loglike(model, design, lower, theta)
        assert analytic == pytest.approx(numerical, rel=1e-6, abs=1e-6)


# ------------------------------------------------- the actual regression
def test_truncreg_coefficient_standard_errors_match_stata(truncreg_fit):
    """The whole point: coefficients' SEs, to Stata's published digits.

    Before the fix these were 6.5e-03 / 5.5e-03 / 6.7e-03 away (0.55%--0.67%).
    A tolerance of 1e-5 is two orders tighter than the old error and three
    orders looser than what the closed-form score actually achieves, so it fails
    loudly if the numerical path ever comes back.
    """

    _model, result = truncreg_fit
    for name, expected in STATA_TRUNCREG["se"].items():
        actual = float(result.bse[name])
        assert actual == pytest.approx(expected, rel=1e-5), (
            f"se({name}) = {actual!r} is {actual / expected - 1:+.2e} away from "
            f"Stata's {expected!r}"
        )


def test_intreg_coefficient_standard_errors_match_stata(intreg_fit):
    _model, result = intreg_fit
    for name, expected in STATA_INTREG["se"].items():
        actual = float(result.bse[name])
        assert actual == pytest.approx(expected, rel=1e-5), (
            f"se({name}) = {actual!r} is {actual / expected - 1:+.2e} away from "
            f"Stata's {expected!r}"
        )


def test_truncreg_point_estimates_are_unchanged(truncreg_fit):
    """The Hessian must not move the estimates -- only their precision.

    A change that improved the SEs by shifting the optimum would be a different
    bug wearing the same clothes, so the coefficients are pinned too.
    """

    _model, result = truncreg_fit
    for name, expected in STATA_TRUNCREG["coef"].items():
        assert float(result.params[name]) == pytest.approx(expected, rel=1e-6)


# ------------------------------------------------ the property the fix buys
@pytest.mark.parametrize("step", [1e-3, 1e-4, 1e-5, 1e-6])
def test_truncreg_standard_errors_are_stable_across_the_step(truncreg_fit, step):
    """The covariance must not depend on the differencing step.

    This is the defect that was fixed.  Second-differencing the log-likelihood
    moved ``se(_cons)`` from 4072.5 to 4045.6 to 4045.8 as the step went
    1e-5 -> 1e-4 -> 1e-3, i.e. by 6.6e-03, 3.1e-05 and 5.3e-06 RELATIVE TO
    STATA.  A first difference of the closed-form score sits within 3e-05 of
    Stata at every one of those steps and within 5e-07 from 1e-4 down.

    ``rel=1e-4`` is the honest bound across the whole ladder: the step is scaled
    by ``max(|theta|, 1)``, and ``_cons`` is ~1867, so at ``step=1e-3`` the
    increment is ~1.9 -- a genuinely large step whose remaining error is plain
    second-order truncation, not the cancellation that used to dominate.  That
    truncation is ~200x smaller than the old error, and it vanishes as the step
    shrinks, which is the signature of a correct first difference.
    """

    model, result = truncreg_fit
    theta = _log_scale_theta(result)
    auto = pd.read_csv("docs/data/auto.csv")
    design = _design(auto)
    price = auto["price"].to_numpy(dtype=float)

    hessian = numerical_hessian(
        lambda point: float(np.sum(model._loglike_with(design, price, point))),
        theta,
        gradient=model._score_obs,
        step=step,
    )

    # truncreg reports sigma rather than ln sigma: d sigma / d ln sigma = sigma.
    sigma = float(np.exp(theta[-1]))
    transform = np.diag([1.0, 1.0, 1.0, sigma])
    covariance = transform @ np.linalg.inv(-hessian) @ transform.T
    standard_errors = np.sqrt(np.diag(covariance))

    expected = np.array(list(STATA_TRUNCREG["se"].values()), dtype=float)
    assert standard_errors == pytest.approx(expected, rel=1e-4), (
        f"at step {step:.0e} the standard errors are "
        f"{np.array2string(standard_errors / expected - 1.0, precision=2)} away "
        "from Stata; the Hessian is once again sensitive to the step size"
    )


def test_intreg_standard_errors_are_stable_across_the_step(intreg_fit):
    model, result = intreg_fit
    theta = np.asarray(result.params, dtype=float)
    auto = pd.read_csv("docs/data/auto.csv")
    design = _design(auto)
    price = auto["price"].to_numpy(dtype=float)

    expected = np.array(list(STATA_INTREG["se"].values()), dtype=float)
    for step in (1e-3, 1e-4, 1e-5, 1e-6):
        hessian = numerical_hessian(
            lambda point: float(
                np.sum(model._loglike_with(design, 0.9 * price, point))
            ),
            theta,
            gradient=model._score_obs,
            step=step,
        )
        standard_errors = np.sqrt(np.diag(np.linalg.inv(-hessian)))
        assert standard_errors == pytest.approx(expected, rel=1e-4), (
            f"at step {step:.0e} the standard errors are "
            f"{np.array2string(standard_errors / expected - 1.0, precision=2)} "
            "away from Stata"
        )


def test_hessian_reports_the_observed_information_not_its_negative(truncreg_fit):
    """``hessian`` is the Hessian OF THE LOG-LIKELIHOOD, i.e. NEGATIVE definite.

    ``_DiscreteBase`` negates it to get the information.  A sign slip on the
    ``mass_sign`` term would leave the matrix looking plausible but wrong, so this
    pins the definiteness directly rather than only the standard errors.
    """

    model, result = truncreg_fit
    hessian = model._make_sm_model().hessian(_log_scale_theta(result))
    assert np.allclose(hessian, hessian.T), "the Hessian must be symmetric"
    eigenvalues = np.linalg.eigvalsh(hessian)
    assert np.all(eigenvalues < 0), (
        f"expected a negative-definite Hessian, got eigenvalues {eigenvalues}"
    )


@pytest.mark.parametrize("lo,hi", [(40., 40.1), (-40.1, -40.), (2., 2.+1e-12), (0., 1e-16)])
@pytest.mark.parametrize("truncated", [False, True])
def test_interval_extreme_mass_and_score(lo, hi, truncated):
    """Integrate relative to the midpoint density to avoid tail underflow."""
    from scipy.integrate import quad

    width = hi - lo
    mid = lo + width / 2
    def moment(order):
        def integrand(t):
            d = width * t
            return (mid + d)**order * np.exp(-d * (mid + d / 2))
        return quad(integrand, -0.5, 0.5)[0]

    mass = moment(0)
    log_density = -0.5 * (np.log(2 * np.pi) + mid**2)
    expected = log_density + np.log(width * mass)
    score = np.array([moment(1) / mass, moment(2) / mass - 1])
    design = np.ones((4, 1))
    y = np.full(4, mid)
    if truncated:
        model = TruncatedRegress(y, design, lower=lo, upper=hi)
        expected = log_density - expected
        score = np.array([mid, mid**2 - 1]) - score
    else:
        model = IntervalRegress(np.full(4, lo), np.full(4, hi), design)
    theta = np.zeros(2)
    np.testing.assert_allclose(model._loglike_with(design, y, theta), expected,
                               rtol=1e-13, atol=1e-12)
    np.testing.assert_allclose(model._score_with(design, y, theta) / len(y), score,
                               rtol=1e-11, atol=3e-10)
