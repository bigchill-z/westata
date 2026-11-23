"""``regress ..., noconstant tsscons``: force the centred total sum of squares, which zeroes df_m and r2.

Section 4.1 records ``hascons``/``tsscons`` as missing. ``tsscons`` is implemented this round; ``hascons`` is a
different (and largely redundant) reporting option and stays recorded.

MEASURED on StataNow 19.5 (200 rows, y with mean ~5 so the centring is visible)::

    regress y x, noconstant            rss 5230.7726  mss 76.719669  r2 .01445498  df_m 1  F 2.9187302
    regress y x, noconstant tsscons    rss 5230.7726  mss 0          r2 .           df_m 0  F 0

``regress.sthlp:174-178`` states the semantics: "``tsscons`` forces the total sum of squares to be computed as though
the model has a constant, that is, as deviations from the mean of the dependent variable... It affects the total sum
of squares and all results derived from the total sum of squares."

WHY df_m IS THE INTERESTING COLUMN: forcing the centred TSS on a no-constant model makes the explained sum of
squares exactly zero -- a no-constant model explains nothing about the mean -- and Stata then reports e(df_m) = 0,
which is what makes the overall F 0. Reproducing only mss = 0 while leaving df_m at 1 would give F = (0/1)/(rss/df_r)
= 0 as well, so the F value alone does NOT distinguish a correct implementation from one that stopped halfway. The
df_m assertion is what does.

THE COEFFICIENTS AND STANDARD ERRORS ARE UNTOUCHED: both rows above share them, because tsscons is a reporting
option that only re-derives quantities built on the TSS.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5.
STATA_NOCONST = {"rss": 5230.7726, "mss": 76.719669, "r2": 0.01445498, "df_m": 1.0, "F": 2.9187302}
STATA_TSSCONS = {"rss": 5230.7726, "mss": 0.0, "df_m": 0.0, "F": 0.0}


def _frame(seed: int = 4401, n: int = 200) -> pd.DataFrame:
    """A non-zero mean on y is essential: with y centred on zero the two specifications coincide and the test would
    pass against an implementation that ignored the option."""
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    return pd.DataFrame({"y": 5.0 + 0.5 * x + rng.normal(size=n), "x": x})


def _fit(**kwargs):
    return ws.Regress.from_formula("y ~ x - 1", _frame()).fit(**kwargs)


def _e(result) -> dict:
    return getattr(result, "e", {}) or {}


def test_tsscons_is_accepted() -> None:
    """THE FEATURE: `fit(tsscons=True)` did not exist."""

    assert np.all(np.isfinite(np.asarray(_fit(tsscons=True).params, dtype=float)))


def test_without_the_option_the_no_constant_fit_matches_stata() -> None:
    e = _e(_fit())
    assert float(e["rss"]) == pytest.approx(STATA_NOCONST["rss"], rel=1e-7)
    assert float(e["mss"]) == pytest.approx(STATA_NOCONST["mss"], rel=1e-6)
    assert float(e["r2"]) == pytest.approx(STATA_NOCONST["r2"], rel=1e-6)


def test_with_the_option_the_derived_quantities_match_stata() -> None:
    e = _e(_fit(tsscons=True))
    assert float(e["rss"]) == pytest.approx(STATA_TSSCONS["rss"], rel=1e-7)
    assert float(e["mss"]) == pytest.approx(STATA_TSSCONS["mss"], abs=1e-10)
    assert float(e["df_m"]) == pytest.approx(STATA_TSSCONS["df_m"], abs=1e-12)
    assert float(e["F"]) == pytest.approx(STATA_TSSCONS["F"], abs=1e-12)


def test_r2_becomes_missing() -> None:
    """Stata prints "." -- the model explains no variation about the mean, so the ratio is undefined, not zero."""

    assert not np.isfinite(float(_e(_fit(tsscons=True))["r2"]))


def test_df_m_is_zero_and_that_is_what_the_follows_from() -> None:
    """THE LOAD-BEARING ASSERTION. mss = 0 alone already makes F = (0/df_m)/(rss/df_r) = 0, so F does not prove
    df_m was adjusted. Stata stores df_m = 0, and only reproducing that shows the whole chain was followed."""

    plain = float(_e(_fit())["df_m"])
    adjusted = float(_e(_fit(tsscons=True))["df_m"])
    assert plain == 1.0
    assert adjusted == 0.0


def test_the_coefficients_and_errors_are_untouched() -> None:
    """tsscons is a reporting option: only TSS-derived quantities move."""

    plain = _fit()
    adjusted = _fit(tsscons=True)
    np.testing.assert_allclose(
        np.asarray(plain.params, dtype=float),
        np.asarray(adjusted.params, dtype=float),
        rtol=0.0,
        atol=0.0,
    )
    np.testing.assert_allclose(
        np.asarray(plain.cov_params(), dtype=float),
        np.asarray(adjusted.cov_params(), dtype=float),
        rtol=0.0,
        atol=0.0,
    )


def test_the_residual_sum_of_squares_is_unchanged() -> None:
    """The RSS depends on the fit, not on how the total is centred -- which is why it must not move."""

    assert float(_e(_fit(tsscons=True))["rss"]) == pytest.approx(
        float(_e(_fit())["rss"]), rel=1e-12
    )


def test_the_option_has_no_effect_when_a_constant_is_present() -> None:
    """Stata's help: "This is a rarely used option that has an effect only when specified with noconstant". Applying
    it to a model that already has a constant must leave everything alone."""

    frame = _frame()
    plain = _e(ws.Regress.from_formula("y ~ x", frame).fit())
    adjusted = _e(ws.Regress.from_formula("y ~ x", frame).fit(tsscons=True))
    assert float(plain["mss"]) == pytest.approx(float(adjusted["mss"]), rel=1e-12)
    assert float(plain["r2"]) == pytest.approx(float(adjusted["r2"]), rel=1e-12)


def test_the_fixture_is_actually_sensitive_to_centring() -> None:
    """A guard on the data: if y had mean zero the two specifications would coincide and every assertion above would
    pass against an implementation that ignored the flag."""

    frame = _frame()
    assert abs(float(frame["y"].mean())) > 1.0
    assert float(_e(ws.Regress.from_formula("y ~ x - 1", frame).fit())["mss"]) > 1.0
