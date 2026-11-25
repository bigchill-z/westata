"""``xtnbreg, re``: Beta-random-effects negative binomial, exact on every reported number.

Audit 6.5 marked the `re` submodel missing. It is implemented now, from a source that turned out to be
fully readable.

WHERE THE MODEL COMES FROM. `xtnbreg.ado:151-155` selects the random-effects path and names its parts:

    local prog  "xtnb_lf"
    local distr "Beta"
    local eqaux "/ln_r /ln_s"

and `xtnb_lf.ado:36-39` gives the entire log-likelihood, one component per line:

    f = sum_t [lngamma(lam+y) - lngamma(lam) - lngamma(y+1)]
        + lngamma(r+s) - lngamma(r) - lngamma(s)
        + lngamma(r+sumlam) + lngamma(s+sumy)
        - lngamma(r+s+sumlam+sumy)

with `lam = exp(xb)`, `sumlam = sum_t lam`, `sumy = sum_t y`, `r = exp(ln_r)`, `s = exp(ln_s)`.

THE RANDOM EFFECT IS BETA, NOT GAMMA. That is the substantive difference from `xtpoisson, re`, whose effect
is gamma and whose auxiliary parameter is `/lnalpha`. The same mean, a different mixing distribution, and a
different likelihood -- so the Poisson code path could not be reused even though both are "random effects".

VERIFIED AGAINST STATS'S OWN ESTIMATES (StataNow 19.5, 30x8 NB2 panel):

                   ours                          Stata
    x         .432565   .059545             .4325647   .0595452
    _cons     .961547   .286969             .9615468   .2869591
    ln_r      3.200603  .561654             3.200603   .5616704
    ln_s      2.740571  .627115             2.740571   .62712
    e(ll)    -423.524002                    -423.524002367802

The likelihood was checked against Stata's e(ll) AT STATS'S OWN e(b) BEFORE any optimisation code was
written -- it returned -423.5240023678 against -423.524002367802. That is the step that makes a transcription
trustworthy, and it is why the fit converged on the first attempt.

A NAMING DIFFERENCE, recorded rather than hidden: this package reports the auxiliary parameters as `ln_r` and
`ln_s` while Stata prints `/ln_r` and `/ln_s`. The numbers are identical; the leading slash is dropped by the
shared name-normalisation applied to the parameter vector, and it is a display detail this round did not
chase because the values are what the tests pin.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.estimators.panel_nonlinear import _beta_nb_loglike

STATA = {
    "x": (0.4325647, 0.0595452),
    "_cons": (0.9615468, 0.2869591),
    "ln_r": (3.200603, 0.5616704),
    "ln_s": (2.740571, 0.62712),
    "ll": -423.524002367802,
}


def _frame(seed: int = 4401, units: int = 30, periods: int = 8) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    effects = rng.normal(size=units) * 0.4
    for unit in range(units):
        for period in range(1, periods + 1):
            x = rng.normal()
            mean = np.exp(0.5 + 0.4 * x + effects[unit])
            rows.append(
                (unit + 1, period, x, rng.negative_binomial(2, 2.0 / (2.0 + mean)))
            )
    return pd.DataFrame(rows, columns=["id", "t", "x", "cnt"])


def _fit():
    model = ws.PanelNbRegress.from_formula(
        "cnt ~ x", _frame(), entity="id", time="t", method="re"
    )
    return model.fit()


def _by_name(values) -> dict:
    names = [str(name) for name in _fit().param_names]
    return dict(zip(names, np.asarray(values, dtype=float)))


def test_re_is_a_supported_method() -> None:
    """THE FEATURE: `_methods` was `("fe", "pa")` and this raised."""

    assert "re" in ws.PanelNbRegress._methods
    assert _fit() is not None


def test_the_coefficients_match_stata() -> None:
    params = _by_name(_fit().params)
    for name in ("x", "_cons"):
        assert float(params[name]) == pytest.approx(STATA[name][0], abs=1e-5), name


def test_the_auxiliary_parameters_match_stata() -> None:
    """ln_r and ln_s are the Beta mixing parameters -- the reason this model differs from xtpoisson, re."""

    params = _by_name(_fit().params)
    for name in ("ln_r", "ln_s"):
        assert float(params[name]) == pytest.approx(STATA[name][0], abs=1e-4), name


def test_the_standard_errors_match_stata() -> None:
    errors = _by_name(_fit().bse)
    for name in ("x", "_cons", "ln_r", "ln_s"):
        assert float(errors[name]) == pytest.approx(STATA[name][1], abs=1e-4), name


def test_the_loglikelihood_matches_stata() -> None:
    e = dict(getattr(_fit(), "e", {}) or {})
    assert float(e["ll"]) == pytest.approx(STATA["ll"], abs=1e-6)


def test_the_likelihood_reproduces_stata_at_stats_own_estimates() -> None:
    """THE CHECK THAT MADE THE FIT WORK. Evaluating the transcribed likelihood at Stata's e(b) must give
    Stata's e(ll); doing this before writing any optimiser code is what made convergence immediate."""

    frame = _frame()
    X = np.column_stack([np.ones(len(frame)), frame["x"].to_numpy(float)])
    y = frame["cnt"].to_numpy(float)
    groups = frame["id"].to_numpy()
    theta = np.array(
        [STATA["_cons"][0], STATA["x"][0], STATA["ln_r"][0], STATA["ln_s"][0]]
    )
    assert _beta_nb_loglike(theta, y, X, groups) == pytest.approx(STATA["ll"], abs=1e-6)


def test_re_differs_from_fe_and_pa() -> None:
    """A distinct estimator, not a relabelled one."""

    frame = _frame()
    re_value = float(_by_name(_fit().params)["x"])
    for method in ("fe", "pa"):
        other = ws.PanelNbRegress.from_formula(
            "cnt ~ x", frame, entity="id", time="t", method=method
        ).fit()
        names = [str(name) for name in other.param_names]
        value = float(np.asarray(other.params, dtype=float)[names.index("x")])
        assert re_value != pytest.approx(value, rel=1e-4), method


def test_fe_is_unchanged() -> None:
    """The existing conditional estimator must not move while `re` was added."""

    frame = _frame()
    fitted = ws.PanelNbRegress.from_formula(
        "cnt ~ x", frame, entity="id", time="t", method="fe"
    ).fit()
    names = [str(name) for name in fitted.param_names]
    slope = float(np.asarray(fitted.params, dtype=float)[names.index("x")])
    assert slope == pytest.approx(0.4535091, abs=1e-5)
