"""``xtprobit, pa``: the population-averaged probit, and a false claim removed from the source.

WHAT THE SOURCE SAID. `PanelProbit`'s docstring claimed:

    Stata offers no fixed-effects or population-averaged ``xtprobit`` in this shape (there is no sufficient
    statistic to condition on for the probit), so any other ``method`` raises UnsupportedError.

THE FIXED-EFFECTS HALF IS TRUE -- the probit has no sufficient statistic to condition on. THE SECOND HALF IS
FALSE. MEASURED on StataNow 19.5 (40 x 8 panel):

    xtprobit y x, re    b .3804898   se .0790906
    xtprobit y x, pa    b .3805973   se .0786420

and `xtprobit.sthlp` documents a whole ``PA_options`` block, with ``e(model)=pa``, ``e(family)=binomial`` and
``e(link)=probit`` stored by the fit. The docstring was asserting a fact about the reference that is not true.

WHY IT IS A LINK CHANGE AND NOT A NEW ESTIMATOR: `_fit_gee` already implements the exchangeable
population-averaged estimator for five family/link pairs, and `_family_labels` already carried the probit entry.
Two places hard-coded the LOGIT derivative and both had to learn the link:

    the estimating equations:  dmu/dbeta = phi(eta) for probit against mu(1-mu) for logit
    the covariance's bread:    the SAME derivative, and it was `sd**2` regardless

MISSING THE SECOND ONE IS THE INSTRUCTIVE PART. With only the equations fixed the coefficient came out exactly
right (.3805973) while the standard error was .1317649 against Stata's .0786420 -- a covariance built from a
different derivative than the estimate. A wrong coefficient is visible; a wrong standard error next to a right
coefficient looks like ordinary numerical disagreement.

Ours now reproduces both: b .3805973, se .0786418.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {
    "re": (0.3804898, 0.0790906),
    "pa": (0.3805973, 0.0786420),
}


def _frame(seed: int = 4401, units: int = 40, periods: int = 8) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    effects = rng.normal(size=units) * 0.5
    rows = []
    for unit in range(units):
        for period in range(1, periods + 1):
            x = rng.normal()
            probability = 1.0 / (1.0 + np.exp(-(0.3 + 0.7 * x + effects[unit])))
            rows.append((unit + 1, period, x, float(rng.random() < probability)))
    return pd.DataFrame(rows, columns=["id", "t", "x", "y"])


def _fit(method=None):
    return ws.PanelProbit.from_formula(
        "y ~ x", _frame(), entity="id", time="t", method=method
    ).fit()


def _estimate(fitted) -> tuple[float, float]:
    names = [str(name) for name in fitted.param_names]
    index = names.index("x")
    return (
        float(np.asarray(fitted.params, dtype=float)[index]),
        float(np.asarray(fitted.bse, dtype=float)[index]),
    )


def test_pa_is_advertised() -> None:
    """THE FEATURE: the class listed only `re` and refused `pa` with a message about Stata not offering it."""

    assert "pa" in ws.PanelProbit._methods


def test_pa_runs() -> None:
    assert _fit("pa") is not None


def test_the_re_fit_matches_stata() -> None:
    slope, error = _estimate(_fit("re"))
    assert slope == pytest.approx(STATA["re"][0], abs=1e-6)
    assert error == pytest.approx(STATA["re"][1], abs=1e-6)


def test_the_pa_coefficient_matches_stata() -> None:
    slope, _ = _estimate(_fit("pa"))
    assert slope == pytest.approx(STATA["pa"][0], abs=1e-6)


def test_the_pa_standard_error_matches_stata() -> None:
    """THE CHECK THAT CATCHES A HALF-DONE LINK CHANGE. With only the estimating equations fixed, this came out
    .1317649 against Stata's .0786420 while the coefficient was already exact."""

    _, error = _estimate(_fit("pa"))
    assert error == pytest.approx(STATA["pa"][1], abs=1e-6)


def test_pa_and_re_are_different_fits() -> None:
    """A guard against `pa` being routed to the random-effects path: the two estimates differ in the fourth
    decimal, which is what Stata reports too."""

    re_slope, _ = _estimate(_fit("re"))
    pa_slope, _ = _estimate(_fit("pa"))
    assert pa_slope != pytest.approx(re_slope, abs=1e-7)


def test_fe_is_still_refused() -> None:
    """THE HALF OF THE OLD CLAIM THAT WAS TRUE. The probit has no sufficient statistic, so `fe` cannot be
    conditioned on -- and the refusal is about `fe`, not about the command."""

    with pytest.raises(Exception, match="fe"):
        _fit("fe")


def test_the_stored_labels_name_the_probit_link() -> None:
    """MEASURED: `xtprobit, pa` stores e(family)=binomial and e(link)=probit, against logit for `xtlogit, pa`.
    Reporting the logit label would be a misreported model rather than a formatting choice."""

    e = dict(getattr(_fit("pa"), "e", {}) or {})
    assert str(e.get("link", "")).lower() == "probit"
    assert "bernoulli" in str(e.get("family", "")).lower()


def test_the_xtlogit_pa_path_is_unchanged() -> None:
    """The link selection must not disturb the logit submodel that already worked."""

    fitted = ws.PanelLogit.from_formula(
        "y ~ x", _frame(), entity="id", time="t", method="pa"
    ).fit()
    e = dict(getattr(fitted, "e", {}) or {})
    assert str(e.get("link", "")).lower() == "logit"
