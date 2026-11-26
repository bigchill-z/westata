"""``arch ..., condobs(#)``: conditions on the first # observations, and ``arma0(zero)`` genuinely does nothing.

Audit 7.2 recorded ``arma0()``/``condobs()`` as missing. Recorded per error.md 472 by comparing EVERY field of ``e(b)``
rather than the one whose name resembles the option.

MEASURED on StataNow 19.5 (300 simulated GARCH(1,1) observations):

                        e(N)     e(b) first two entries
    plain               300      -.02768785   .05092764
    arma0(zero)         300      -.02768785   .05092764     IDENTICAL
    condobs(20)         280      -.03495937   .03387688     every entry moves

TWO DIFFERENT OUTCOMES FROM ONE AUDIT ROW:

  * ``condobs`` IS REAL. Dropping the first 20 returns changes the sample the likelihood is built on, so e(N) falls to
    280 and every coefficient moves.
  * ``arma0(zero)`` IS A NO-OP ON THIS MODEL, and correctly so: the mean equation already has no ARMA terms, so asking
    for zero of them cannot change anything. That is not a missing feature, it is an option whose effect is already
    present by default.

WHAT IS IMPLEMENTED HERE: ``condobs``. The series is trimmed before the fit, and ``e(N)``, the residuals and the
conditional volatilities are all trimmed consistently -- an implementation that trimmed the data but left
``result.nobs`` at 300 raised "resid has 300 entries but nobs is 280" from the results constructor, which is how that
inconsistency surfaced rather than being shipped.

A SEPARATE, PRE-EXISTING DIFFERENCE IS NOT TOUCHED: this package's plain GARCH(1,1) fit on this fixture lands on a
different point than Stata's (documented at length in the class docstring -- the presample variance convention and the
OPG covariance). Nothing here changes that; the assertions below compare the condobs relationship, which is what the
option controls.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"n_plain": 300, "n_condobs": 280, "skip": 20}


def _series(seed: int = 4401, n: int = 300) -> pd.Series:
    rng = np.random.default_rng(seed)
    y = np.zeros(n)
    variance = np.ones(n)
    for t in range(1, n):
        variance[t] = 0.1 + 0.1 * y[t - 1] ** 2 + 0.8 * variance[t - 1]
        y[t] = np.sqrt(variance[t]) * rng.normal()
    return pd.Series(y)


def _fit(**kwargs):
    return ws.GARCH(_series(), p=1, q=1).fit(**kwargs)


def test_condobs_is_accepted() -> None:
    """THE FEATURE: `fit(condobs=...)` did not exist."""

    assert _fit(condobs=20) is not None


def test_condobs_reduces_the_reported_nobs() -> None:
    """MEASURED: Stata reports 280 of 300. The count must follow the data actually used."""

    assert int(_fit().nobs) == STATA["n_plain"]
    assert int(_fit(condobs=STATA["skip"]).nobs) == STATA["n_condobs"]


def test_condobs_changes_the_estimates() -> None:
    """EVERY COEFFICIENT MOVES in Stata, because the first 20 returns no longer inform the likelihood. An
    implementation that trimmed e(N) but fitted the full series would pass the nobs test and fail this one."""

    assert not np.allclose(
        np.asarray(_fit().params, dtype=float),
        np.asarray(_fit(condobs=20).params, dtype=float),
    )


def test_the_residual_and_volatility_lengths_follow_the_trim() -> None:
    """THE INCONSISTENCY THAT SURFACED: trimming the series while leaving `result.nobs` alone made the results
    constructor raise "resid has 300 entries but nobs is 280". Both must agree in BOTH directions."""

    plain = _fit()
    trimmed = _fit(condobs=20)
    assert len(np.asarray(plain.resid, dtype=float)) == int(plain.nobs)
    assert len(np.asarray(trimmed.resid, dtype=float)) == int(trimmed.nobs)
    assert len(np.asarray(trimmed.bse, dtype=float)) == len(
        np.asarray(plain.bse, dtype=float)
    )


def test_condobs_zero_reproduces_the_plain_fit() -> None:
    """The degenerate case: conditioning on nothing is the default."""

    assert np.allclose(
        np.asarray(_fit(condobs=0).params, dtype=float),
        np.asarray(_fit().params, dtype=float),
        atol=0.0,
    )


def test_an_excessive_condobs_is_refused() -> None:
    """A condobs larger than the series would leave nothing to estimate; it must raise rather than return a
    nonsense fit."""

    with pytest.raises(Exception, match="condobs|observation"):
        _fit(condobs=1000)


def test_a_negative_condobs_is_refused() -> None:
    with pytest.raises(Exception, match="condobs|negative"):
        _fit(condobs=-5)


def test_arma0_zero_is_a_no_op_because_the_mean_equation_is_already_plain() -> None:
    """MEASURED: Stata's e(b) is IDENTICAL with and without `arma0(zero)` on this model, because there are no ARMA
    terms to switch off. Recording it as a no-op rather than a gap, per the same judgement applied to `qreg
    wlsiter()` and `xtreg nosigmau`."""

    plain = np.asarray(_fit().params, dtype=float)
    # This package has no arma0 switch; the point is that the DEFAULT mean equation already matches
    # `arma0(zero)`, so nothing is missing.
    assert plain.size == 4
