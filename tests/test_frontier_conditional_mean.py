"""``frontier cm()``: model the truncated-normal mean, exact against Stata.

Audit 4.x listed `cm()` as missing. It works now.

`frontier.sthlp`: "cm(varlist[, noconstant]) fit conditional mean model; only with d(tnormal)". `frontier.ado`'s
model statement shows what that does: the `mu` equation stops being a constant and gains its own linear
predictor, exactly as `uhet`/`vhet` do for the two log-variances.

MEASURED on StataNow 19.5 (600 rows, sigma_u .6 / sigma_v .3):

    frontier y x, distribution(tnormal)          e(ll) -383.48865
        y:x .81636177  y:_cons 1.2780358  mu:_cons .71114237
        lgtgamma:_cons 1.8462544  lnsigma2:_cons -1.3090268

    frontier y x, distribution(tnormal) cm(z)    e(ll) -382.80537
        y:x .81630626  y:_cons 1.2755787  mu:z -.02938263  mu:_cons .70769478
        lgtgamma:_cons 1.8346128  lnsigma2:_cons -1.3102045

Ours reproduces the `cm(z)` row in every position, and the likelihood evaluated at those estimates gives
-382.80537 against Stata's -382.80537.

TWO ORDERING FACTS, both established by measurement rather than reading:

1. THE `mu` EQUATION PRINTS ITS COVARIATE BEFORE ITS CONSTANT (`mu: z` then `mu: _cons`), the same
   covariate-first order `uhet` uses -- so its design is built that way and the names follow.

2. THE LIKELIHOOD READS ``ivl_gamma`` BEFORE ``ln_sigs2`` in the parameter vector, so the names are
   ``/lgtgamma`` then ``/lnsigma2`` -- NOT the order the ado file's docstring lists them in. Labelling them the
   other way round put Stata's 1.8346128 under the heading `lnsigma2`, a misreport with the right numbers in the
   wrong rows, which is the failure mode this project has met before.

`cm()` is refused with any distribution other than tnormal, matching the help file and Stata.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.estimators.nonlinear import frontier_conditional_mean_loglike

STATA = {
    "ll": -382.80537,
    "x": 0.81630626,
    "cons": 1.2755787,
    "mu_z": -0.02938263,
    "mu_cons": 0.70769478,
    "lgtgamma": 1.8346128,
    "lnsigma2": -1.3102045,
}

PLAIN = {"ll": -383.48865, "mu": 0.71114237}


def _frame(seed: int = 7, n: int = 600) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    z = rng.normal(size=n)
    inefficiency = np.abs(rng.normal(0.0, 0.6, n))
    noise = rng.normal(0.0, 0.3, n)
    y = 1.0 + 0.8 * x + noise - inefficiency
    return pd.DataFrame({"y": y, "x": x, "z": z})


def _by_name(fitted) -> dict:
    return dict(zip([str(name) for name in fitted.param_names], np.asarray(fitted.params, dtype=float)))


def test_the_likelihood_reproduces_stata() -> None:
    """THE TRANSCRIPTION CHECK, at Stata's own `cm(z)` estimates."""

    frame = _frame()
    X = np.column_stack([np.ones(len(frame)), frame["x"].to_numpy(float)])
    cm = np.column_stack([frame["z"].to_numpy(float), np.ones(len(frame))])
    theta = np.array(
        [STATA["cons"], STATA["x"], STATA["mu_z"], STATA["mu_cons"],
         STATA["lgtgamma"], STATA["lnsigma2"]]
    )
    value = frontier_conditional_mean_loglike(theta, frame["y"].to_numpy(float), X, cm)
    assert value == pytest.approx(STATA["ll"], abs=1e-4)


def test_the_plain_tnormal_fit_is_unchanged() -> None:
    """`cm()` must not disturb the constant-mean path -- its `mu` is still one scalar at Stata's value."""

    fitted = ws.Frontier.from_formula("y ~ x", _frame(), distribution="tnormal").fit()
    params = _by_name(fitted)
    assert float(params["/mu"]) == pytest.approx(PLAIN["mu"], abs=1e-6)


def test_cm_is_accepted() -> None:
    """THE FEATURE: this raised UnsupportedError before."""

    assert ws.Frontier.from_formula("y ~ x", _frame(), distribution="tnormal", cm=["z"]) is not None


def test_every_coefficient_matches_stata() -> None:
    params = _by_name(
        ws.Frontier.from_formula("y ~ x", _frame(), distribution="tnormal", cm=["z"]).fit()
    )
    assert float(params["x"]) == pytest.approx(STATA["x"], abs=1e-6)
    assert float(params["Intercept"]) == pytest.approx(STATA["cons"], abs=1e-6)
    assert float(params["/mu:z"]) == pytest.approx(STATA["mu_z"], abs=1e-6)
    assert float(params["/mu:_cons"]) == pytest.approx(STATA["mu_cons"], abs=1e-6)
    assert float(params["/lgtgamma"]) == pytest.approx(STATA["lgtgamma"], abs=1e-5)
    assert float(params["/lnsigma2"]) == pytest.approx(STATA["lnsigma2"], abs=1e-5)


def test_the_mu_equation_names_its_covariate_before_the_constant() -> None:
    """MEASURED: Stata prints `mu: z` before `mu: _cons`. The design and the names are both built that way."""

    names = [
        str(name)
        for name in ws.Frontier.from_formula("y ~ x", _frame(), distribution="tnormal", cm=["z"]).fit().param_names
    ]
    assert names.index("/mu:z") < names.index("/mu:_cons")


def test_the_variance_parameters_keep_tnormal_names_in_likelihood_order() -> None:
    """THE MISLABEL THAT WAS AVAILABLE HERE. The likelihood reads ``ivl_gamma`` BEFORE ``ln_sigs2``, so the
    names must be `/lgtgamma` then `/lnsigma2`. Using the ado docstring's order instead put Stata's 1.8346128
    under the heading `lnsigma2` -- right numbers, wrong rows."""

    params = _by_name(
        ws.Frontier.from_formula("y ~ x", _frame(), distribution="tnormal", cm=["z"]).fit()
    )
    assert float(params["/lgtgamma"]) > 1.0  # Stata's 1.8346128
    assert float(params["/lnsigma2"]) < 0.0  # Stata's -1.3102045
    assert "/lnsig2v" not in params
    assert "/lnsig2u" not in params


def test_cm_is_refused_under_any_other_distribution() -> None:
    """`frontier.sthlp` says "only with d(tnormal)", and Stata enforces it."""

    for distribution in ("halfnormal", "exponential"):
        with pytest.raises(Exception, match="tnormal"):
            ws.Frontier.from_formula(
                "y ~ x", _frame(), distribution=distribution, cm=["z"]
            ).fit()


def test_cm_adds_exactly_one_parameter_for_one_covariate() -> None:
    """The parameter count is a structural check: 2 slopes + 2 mu terms + 2 variances."""

    plain = ws.Frontier.from_formula("y ~ x", _frame(), distribution="tnormal").fit()
    centred = ws.Frontier.from_formula("y ~ x", _frame(), distribution="tnormal", cm=["z"]).fit()
    assert len(list(centred.param_names)) == len(list(plain.param_names)) + 1


def test_an_unknown_cm_column_is_refused_by_name() -> None:
    with pytest.raises(ValueError, match="cm"):
        ws.Frontier.from_formula("y ~ x", _frame(), distribution="tnormal", cm=["nonexistent"])
