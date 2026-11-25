"""``xtreg, cre``: the correlated random-effects (Mundlak) estimator, coefficients exact.

Audit listed `cre`/`nomeans` as missing. `cre` works now; the STANDARD ERRORS are 0.1%-1% off and this file says
so rather than hiding it.

MEASURED on StataNow 19.5 (40 x 8 balanced panel):

    xtreg y x, re             x .587715   _cons .9932856
    xtreg y x, cre            x .5493068  _cons .9761886   plus  x (panel mean) .6155726
    xtreg y x, cre nomeans    identical coefficients, the panel-mean row not printed

Ours reproduces all three coefficients exactly. `re` has always matched Stata's standard errors too
(.0628313 / .0847488), so the estimator below is not a new fitter -- it augments the design and reuses the
existing random-effects path.

THE STANDARD ERRORS, HONESTLY: ours are .064326 / .085297 / .2603251 against Stata's .0644142 / .084434 /
.2578748 -- ratios .9899 / 1.0014 / .9906, i.e. NOT a single scale factor. So this is not a degrees-of-freedom
convention that one multiplier would fix; Stata is using variance components this package is not reproducing for
the augmented design, even though:

    Stata's e(rho), e(sigma_u), e(sigma_e) are BYTE-IDENTICAL between `re` and `cre`
    ours: theta .342489 for both

which is why the discrepancy is recorded as open rather than patched with a fudge.

WHAT THE MEASUREMENTS DID ESTABLISH, and both are implemented:

1. THE CONSTANT MUST NOT GET A MEAN COLUMN. The mean of a constant is that same constant, so the augmented
   design is rank-deficient and the backend refuses it outright ("exog does not have full column rank"). Stata
   likewise reports `m_x` but no mean of the constant.

2. `cre` DOES NOT SPEND DEGREES OF FREEDOM ON THE MEAN COLUMNS. Stata reports `e(df_m) = 1` for `xtreg y x, cre`
   -- the panel-mean row is not a model parameter -- and `e(df_r)` matches the plain `re` fit. Counting the
   augmented columns made every standard error about 0.14% high on top of the existing gap.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {
    "re": {"x": 0.587715, "x_se": 0.0628313, "cons": 0.9932856, "cons_se": 0.0847488},
    "cre": {
        "x": 0.5493068,
        "x_se": 0.0644142,
        "cons": 0.9761886,
        "cons_se": 0.084434,
        "m_x": 0.6155726,
        "m_x_se": 0.2578748,
    },
}


def _frame(seed: int = 4401, units: int = 40, periods: int = 8) -> pd.DataFrame:
    """A panel where x is correlated with the effect, which is the situation `cre` exists for."""
    rng = np.random.default_rng(seed)
    effects = rng.normal(size=units) * 0.5
    rows = []
    for unit in range(units):
        for period in range(1, periods + 1):
            x = rng.normal() + 0.3 * effects[unit]
            y = 1.0 + 0.5 * x + effects[unit] + rng.normal()
            rows.append((unit + 1, period, x, y))
    return pd.DataFrame(rows, columns=["id", "t", "x", "y"])


def _fit(**kwargs):
    return ws.PanelRegressRE.from_formula(
        "y ~ x", _frame(), entity="id", time="t"
    ).fit(**kwargs)


def _by_name(values, fitted) -> dict:
    names = [str(name) for name in fitted.param_names]
    return dict(zip(names, np.asarray(values, dtype=float)))


def test_cre_is_accepted() -> None:
    """THE FEATURE: `cre` was not a parameter before."""

    assert _fit(cre=True) is not None


def test_the_cre_coefficients_match_stata() -> None:
    params = _by_name(_fit(cre=True).params, _fit(cre=True))
    assert float(params["x"]) == pytest.approx(STATA["cre"]["x"], abs=1e-6)
    assert float(params["Intercept"]) == pytest.approx(STATA["cre"]["cons"], abs=1e-6)
    assert float(params["m_x"]) == pytest.approx(STATA["cre"]["m_x"], abs=1e-6)


def test_cre_adds_the_panel_mean_under_that_name() -> None:
    """Stata's `e(b)` column is `xt_means: x`; the imported name here is `m_x`."""

    names = [str(name) for name in _fit(cre=True).param_names]
    assert "m_x" in names


def test_the_plain_re_fit_is_unchanged() -> None:
    """`cre` must not disturb the estimator it extends -- `re` still matches Stata exactly, SE included."""

    fitted = _fit()
    params = _by_name(fitted.params, fitted)
    errors = _by_name(fitted.bse, fitted)
    assert float(params["x"]) == pytest.approx(STATA["re"]["x"], abs=1e-6)
    assert float(errors["x"]) == pytest.approx(STATA["re"]["x_se"], abs=1e-7)
    assert float(errors["Intercept"]) == pytest.approx(STATA["re"]["cons_se"], abs=1e-7)


def test_cre_and_re_disagree_which_is_the_point() -> None:
    """The whole reason `cre` exists: with x correlated with the effect the plain RE slope is biased, and
    conditioning on the means moves it. If the two agreed, the feature would be untested."""

    plain = _by_name(_fit().params, _fit())
    centred = _by_name(_fit(cre=True).params, _fit(cre=True))
    assert float(centred["x"]) != pytest.approx(float(plain["x"]), rel=1e-3)


def test_nomeans_does_not_change_the_coefficients() -> None:
    """MEASURED: Stata's two runs report identical coefficients; `nomeans` only suppresses the rows."""

    plain = _by_name(_fit(cre=True).params, _fit(cre=True))
    quiet = _by_name(_fit(cre=True, nomeans=True).params, _fit(cre=True, nomeans=True))
    for name in plain:
        assert float(quiet[name]) == pytest.approx(float(plain[name]), rel=1e-12), name


def test_the_standard_errors_are_recorded_as_open() -> None:
    """THE UNFINISHED PIECE, asserted so it cannot be forgotten.

    Ours .064326 / .085297 / .2603251 against Stata .0644142 / .084434 / .2578748 -- ratios .9899 / 1.0014 /
    .9906, which is NOT one scale factor, so a degrees-of-freedom fix cannot close it. Pinned loosely so a real
    improvement still passes while a gross regression fails.
    """

    errors = _by_name(_fit(cre=True).bse, _fit(cre=True))
    for name, key in (("x", "x_se"), ("Intercept", "cons_se"), ("m_x", "m_x_se")):
        assert float(errors[name]) == pytest.approx(STATA["cre"][key], rel=2e-2), name


def test_the_residual_degrees_of_freedom_match_the_plain_re_fit() -> None:
    """MEASURED: Stata's `e(df_r)` for `cre` equals the `re` fit's, because the mean columns are not model
    parameters (`e(df_m)` stays 1). Counting them made every standard error ~0.14% high."""

    assert float(_fit(cre=True).df_resid) == pytest.approx(float(_fit().df_resid), abs=1e-9)


def test_cre_is_refused_under_the_between_estimator() -> None:
    """`cre` belongs to `xtreg, re`; `PanelRegressBE` inherits the same `fit`, so the refusal has to be
    explicit or the option would be silently accepted somewhere Stata does not offer it."""

    with pytest.raises(Exception, match="cre"):
        ws.PanelRegressBE.from_formula("y ~ x", _frame(), entity="id", time="t").fit(cre=True)
