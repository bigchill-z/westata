"""Every key in ``result.e`` must be a macro Stata actually stores for that command.

This file exists because two PHANTOM macros were found by diffing ``result.e`` against Stata's real
``e()`` block. Neither was a numeric error -- both were names in the public surface that Stata does not
have, so anything comparing the two (a serialiser, a diff harness, a user printing the block) saw keys
that are not part of the contract.

MEASURED on StataNow 19.5, after ``quietly regress y x``::

    display e(sigma)          -> .   (missing; the scale is e(rmse))
    display e(_aic_is_stata)  -> .   (missing)

so ``regress`` had been publishing:

* ``"sigma": rmse`` -- a duplicate of ``e(rmse)`` under a name this command does not use. Commands
  that DO store ``e(sigma)`` (``tobit``, ``heckman``, ``truncreg``, ``intreg``, ``etregress``) keep it;
  only the ``regress`` copy was wrong.
* ``"_aic_is_stata": False`` -- an INTERNAL flag for the summary renderer, leaked into the macro
  surface. It is per-instance state and now lives on the result object.

The accessor ``result._aic_is_stata`` still answers the question, and still honours the old key for
results built before the change, so nothing downstream broke.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: ``regress``'s real e() macros, measured. Deliberately a LIST of the ones this package publishes so
#: a newly added macro fails the subset test below instead of silently joining the surface.
STATA_REGRESS_SCALARS = {
    "N", "df_m", "df_r", "r2", "r2_a", "rmse", "F", "ll", "ll_0", "mss", "rss", "rank", "sum_w",
}
STATA_REGRESS_MACROS = {"cmd", "cmdline", "depvar", "title", "vce", "estat_cmd", "marginsok",
                        "model", "properties", "predict"}


def _frame(seed: int = 3301) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 300
    x = rng.normal(size=n)
    return pd.DataFrame({"y": 1.0 + 0.5 * x + rng.normal(size=n), "x": x})


def test_regress_has_no_sigma_macro() -> None:
    """MEASURED: `display e(sigma)` after `regress y x` prints "." -- the scale is e(rmse)."""

    result = ws.Regress.from_formula("y ~ x", _frame()).fit()
    assert "sigma" not in result.e
    # The value is still reachable under the name Stata uses.
    assert float(result.e["rmse"]) > 0.0


def test_regress_has_no_internal_flag_macro() -> None:
    """The flag is per-instance state; publishing it put a non-Stata name in `e`."""

    result = ws.Regress.from_formula("y ~ x", _frame()).fit()
    assert "_aic_is_stata" not in result.e
    for key in result.e:
        assert not str(key).startswith("_"), f"{key!r} looks internal but is in e()"


def test_the_flag_still_works_through_the_accessor() -> None:
    """`aic`/`bic` must keep the two-definition contract after moving the flag."""

    result = ws.Regress.from_formula("y ~ x", _frame()).fit()
    assert result._aic_is_stata is False
    # The stored macro is the package's Gaussian-deviance value; the property is the Stata-scale one.
    assert float(result.aic) != pytest.approx(float(result.e["aic"]), rel=1e-6)


def test_the_old_key_is_still_honoured() -> None:
    """Backwards compatibility: a result built with the flag inside `e` must behave the same.

    ``StataResults`` accepts an ``e`` mapping directly, which is how hand-built results and older
    pickles arrive.
    """

    from westata.results.base import StataResults

    legacy = StataResults(
        params=np.array([1.0, 2.0]),
        param_names=["Intercept", "x"],
        cov=np.eye(2),
        resid=np.zeros(3),
        fittedvalues=np.zeros(3),
        nobs=3.0,
        df_resid=1.0,
        df_model=1.0,
        dist="t",
        model_name="regress",
        cov_type="nonrobust",
        e={"aic": 10.0, "bic": 11.0, "ll": -5.0, "df_m": 1.0, "_aic_is_stata": False},
    )
    assert legacy._aic_is_stata is False
    assert float(legacy.aic) != pytest.approx(10.0, rel=1e-12)


def test_regress_keys_are_all_stata_keys() -> None:
    """The subset check: nothing in `e` may be absent from Stata's own list for this command."""

    result = ws.Regress.from_formula("y ~ x", _frame()).fit()
    ours = set(result.e.keys())
    stata = STATA_REGRESS_SCALARS | STATA_REGRESS_MACROS
    # `aic`/`bic` are this package's documented convenience numbers (see test_aic_two_definitions);
    # they are listed here so the exception is explicit rather than silent.
    allowed_extras = {"aic", "bic", "vcetype"}
    unknown = ours - stata - allowed_extras
    assert not unknown, f"e() keys Stata does not have: {sorted(unknown)}"


def test_the_commands_that_do_store_sigma_keep_it() -> None:
    """The removal above is specific to `regress`; the limited-dependent family really does store it.

    MEASURED: `tobit y x, ll(0)` posts e(sigma), and so do heckman/truncreg/intreg/etregress.
    """

    rng = np.random.default_rng(3301)
    n = 300
    x = rng.normal(size=n)
    y = np.maximum(1.0 + 0.5 * x + rng.normal(size=n), 0.0)
    frame = pd.DataFrame({"y": y, "x": x})
    result = ws.Tobit.from_formula("y ~ x", frame, lower=0.0).fit()
    assert "sigma" in result.e
    assert float(result.e["sigma"]) > 0.0


# ------------------------------------------------------------------ e(model) / e(predict)
#: MEASURED on StataNow 19.5, one command at a time.
STATA_MODEL_AND_PREDICT = {
    "regress": ("ols", "regres_p"),
    "logit": (None, "logit_p"),
    "probit": (None, "probit_p"),
    "poisson": (None, "poisso_p"),
    "nbreg": (None, "nbreg_p"),
}


def _fits_for_macros():
    rng = np.random.default_rng(3301)
    n = 300
    x = rng.normal(size=n)
    frame = pd.DataFrame(
        {
            "x": x,
            "y": 1.0 + 0.5 * x + rng.normal(size=n),
            "yb": (rng.uniform(size=n) < 1.0 / (1.0 + np.exp(-(0.3 + 0.7 * x)))).astype(float),
            "yp": rng.poisson(np.exp(0.3 + 0.5 * x)).astype(float),
        }
    )
    return {
        "regress": ws.Regress.from_formula("y ~ x", frame).fit(),
        "logit": ws.Logit.from_formula("yb ~ x", frame).fit(),
        "probit": ws.Probit.from_formula("yb ~ x", frame).fit(),
        "poisson": ws.Poisson.from_formula("yp ~ x", frame).fit(),
        "nbreg": ws.NegativeBinomial.from_formula("yp ~ x", frame).fit(),
    }


@pytest.mark.parametrize("command", sorted(STATA_MODEL_AND_PREDICT))
def test_e_model_matches_stata(command: str) -> None:
    """ONLY `regress` stores ``e(model)``. The map used to publish it for all five, with family
    names ("logistic", "probit", "poisson", "negbin") that Stata never writes."""

    expected_model, _ = STATA_MODEL_AND_PREDICT[command]
    result = _fits_for_macros()[command]
    if expected_model is None:
        assert "model" not in result.e
    else:
        assert result.e["model"] == expected_model


@pytest.mark.parametrize("command", sorted(STATA_MODEL_AND_PREDICT))
def test_e_predict_matches_stata(command: str) -> None:
    """Including `poisson`'s ``poisso_p`` -- eight characters, one ``n`` short of the command."""

    _, expected_predict = STATA_MODEL_AND_PREDICT[command]
    assert _fits_for_macros()[command].e["predict"] == expected_predict
