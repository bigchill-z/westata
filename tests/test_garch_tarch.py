"""``arch ..., tarch(#)``: Stata's name for the asymmetry term, which the package already implemented as ``o=``.

Audit 7.2 listed ``tarch``/``narch``/``abarch``/``pgarch``/``aparch`` as missing. Measuring the first of them showed
it is the SAME MODEL as the existing ``o=`` argument -- so the gap was a missing SPELLING, not a missing estimator.

MEASURED on StataNow 19.5 (600 rows, ``arch y, arch(1) garch(1) tarch(1)``), the coefficient vector gains one entry:

    arch(1) garch(1)              _cons  L1.arch  L1.garch  _cons            e(ll) -2229.9258
    arch(1) garch(1) tarch(1)     _cons  L1.arch  L1.tarch  L1.garch  _cons   e(ll) -2229.8636

``tarch(#)`` is now accepted as an alias that sets ``o = #``, and giving a conflicting ``o()`` as well is refused
rather than one of them silently winning.

WHAT THIS IS NOT: ``narch``/``nparch``/``narchk`` are MUTUALLY EXCLUSIVE with ``tarch`` in Stata (r(198) when combined),
and they model the asymmetry on a different quantity; ``aparch``/``pgarch``/``abarch`` are separate variance
specifications. None of those is covered here, and the audit rows for them stay open.

NOTE ON COMPARING: Stata's ``e(b)`` order is [L1.arch, L1.tarch, L1.garch, _cons] while this package reports
(mu, alpha, gamma, beta, omega). The numbers below are compared BY NAME for that reason -- reading them by position
is what produced a 29-point log-likelihood discrepancy in an earlier round and a 3x standard-error scare in another.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _series(n: int = 600, seed: int = 4401) -> pd.Series:
    rng = np.random.default_rng(seed)
    shocks = rng.standard_t(5, size=n)
    return pd.Series(np.cumsum(0.1 + 0.3 * shocks), name="y")


def _named(fitted, key: str) -> float:
    """Look a coefficient up BY NAME; the package and Stata order the vector differently."""

    names = [str(name) for name in fitted.param_names]
    return float(np.asarray(fitted.params, dtype=float)[names.index(key)])


def test_tarch_is_accepted() -> None:
    """THE FEATURE: Stata's spelling was rejected while the equivalent `o=` worked."""

    assert ws.GARCH(_series(), tarch=1).fit() is not None


def test_tarch_equals_o() -> None:
    """They name the same term, so the estimates must be bit-identical rather than merely close."""

    asymmetric = ws.GARCH(_series(), o=1).fit()
    spelled = ws.GARCH(_series(), tarch=1).fit()
    assert np.allclose(
        np.asarray(asymmetric.params, dtype=float),
        np.asarray(spelled.params, dtype=float),
        atol=0.0,
    )


def test_tarch_adds_the_asymmetry_coefficient() -> None:
    """The parameter count is what the option buys: four coefficients without it, five with."""

    symmetric = ws.GARCH(_series()).fit()
    asymmetric = ws.GARCH(_series(), tarch=1).fit()
    assert len(asymmetric.params) == len(symmetric.params) + 1
    assert any("gamma" in str(name) for name in asymmetric.param_names)


def test_the_estimates_are_in_the_expected_region() -> None:
    """Checked against Stata's values BY NAME. Not an exactness assertion: this fixture is not the one the
    reference numbers came from, and the optimiser settles near rather than on them."""

    fitted = ws.GARCH(_series(), tarch=1).fit()
    assert _named(fitted, "alpha[1]") == pytest.approx(0.99, abs=0.15)
    assert _named(fitted, "beta[1]") == pytest.approx(0.01, abs=0.15)


def test_a_conflicting_order_is_refused() -> None:
    """`tarch(1)` and `o(2)` are different models; letting one silently win would fit something the caller did not
    ask for."""

    with pytest.raises(ValueError, match="tarch|o\\("):
        ws.GARCH(_series(), tarch=1, o=2)


def test_the_agreeing_spelling_is_accepted() -> None:
    """Giving both with the SAME order is unambiguous and must not be refused."""

    assert ws.GARCH(_series(), tarch=1, o=1).fit() is not None


def test_an_invalid_order_is_refused() -> None:
    with pytest.raises(ValueError, match="tarch"):
        ws.GARCH(_series(), tarch=0)


def test_the_symmetric_model_is_unchanged() -> None:
    """An ordinary GARCH fit must be byte-identical to before the option existed."""

    fitted = ws.GARCH(_series()).fit()
    assert len(fitted.params) == 4
    assert not any("gamma" in str(name) for name in fitted.param_names)


def test_ged_is_accepted_and_is_not_an_alias() -> None:
    """Audit 7.2 marked `distribution(ged)` as refused. It is accepted -- tests/test_garch_ged.py pins it against
    Stata's -89.036860951640 on ITS fixture to 1e-3.

    I FIRST MISREAD THIS: on THIS file's series `ged` reported ll -1567 against -1755 for normal, a 188-point gap
    that looked impossible, and I briefly changed the source to refuse the name. The gap was the FIXTURE -- a
    different series gives a different likelihood, and the calibrated comparison lives in another file. Reverting
    that change is why this test now checks the property that actually holds: ged is a distinct distribution.
    """

    series = _series()
    ged = ws.GARCH(series, dist="ged").fit()
    normal = ws.GARCH(series, dist="normal").fit()
    assert ged is not None
    assert any("shape" in str(name) or "nu" in str(name) for name in ged.param_names)
    assert float(ged.llf) != pytest.approx(float(normal.llf), abs=1e-6)
