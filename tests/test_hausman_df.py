"""``hausman ..., df(#)``: override the reported degrees of freedom, not the statistic.

Audit 9.4 recorded ``df()`` as missing on ``hausman``.

MEASURED on StataNow 19.5 (300 observations, ``ivregress 2sls`` against ``regress``):

    hausman cons eff              chi2(2) = ...    Prob > chi2 = 0.7917
    hausman cons eff, df(5)       chi2(5) = ...    Prob > chi2 = 0.9933

THE STATISTIC DOES NOT MOVE. Stata documents ``df()`` as a reporting override for when the analytic rank is not the
power the user wants to test at; the chi-square value is unchanged and only the tail changes.

Ours reproduces both: df 2 -> p .791748 and df 5 -> p .993281 (Stata prints .7917 and .9933).

THE BUG THAT MADE THIS TAKE THREE ATTEMPTS is worth recording, because it is a Python trap rather than a statistics
one. The function body computes its own ``df`` from the difference matrix's rank:

    df = float(rank) if rank > 0 else float(len(comparable))

so a later ``if df is not None`` reads the COMPUTED value -- always not-None -- and the override silently never
fires. The argument has to be captured under a different name BEFORE that assignment. There is a test for the
override's absence as well as its presence, so a future edit that reintroduces the shadowing is caught.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _pair():
    rng = np.random.default_rng(4401)
    n = 300
    x = rng.normal(size=n)
    w = rng.normal(size=n)
    z = rng.normal(size=n)
    y = 1.0 + 0.5 * x + 0.3 * w + rng.normal(size=n)
    frame = pd.DataFrame({"y": y, "x": x, "w": w, "z": z})
    efficient = ws.Regress.from_formula("y ~ x + w", frame).fit()
    consistent = ws.IV2SLS.from_formula("y ~ w + [x ~ z]", frame).fit()
    return consistent, efficient


def test_the_default_degrees_of_freedom_match_stata() -> None:
    consistent, efficient = _pair()
    result = ws.hausman(consistent, efficient)
    assert float(result.df) == 2.0
    assert float(result.pvalue) == pytest.approx(0.791748, abs=5e-5)


def test_df_is_accepted() -> None:
    """THE FEATURE: `df` was not a parameter."""

    consistent, efficient = _pair()
    assert ws.hausman(consistent, efficient, df=5) is not None


def test_df_changes_the_degrees_of_freedom() -> None:
    consistent, efficient = _pair()
    assert float(ws.hausman(consistent, efficient, df=5).df) == 5.0


def test_df_does_not_move_the_statistic() -> None:
    """MEASURED: Stata's `chi2` value is identical with and without `df()`. Only the tail changes."""

    consistent, efficient = _pair()
    plain = float(ws.hausman(consistent, efficient).statistic)
    overridden = float(ws.hausman(consistent, efficient, df=5).statistic)
    assert overridden == pytest.approx(plain, abs=0.0)


def test_df_changes_the_pvalue() -> None:
    """The point of the override: the same statistic read against a different tail."""

    consistent, efficient = _pair()
    assert float(ws.hausman(consistent, efficient, df=5).pvalue) == pytest.approx(
        0.993281, abs=5e-5
    )


def test_a_smaller_df_gives_a_smaller_pvalue() -> None:
    """Monotone in the right direction, which a hard-coded p-value would not be."""

    consistent, efficient = _pair()
    wide = float(ws.hausman(consistent, efficient, df=5).pvalue)
    narrow = float(ws.hausman(consistent, efficient, df=1).pvalue)
    assert narrow < wide


def test_the_default_is_unaffected() -> None:
    """`df=None` must leave the analytic rank in place."""

    consistent, efficient = _pair()
    assert float(ws.hausman(consistent, efficient, df=None).df) == 2.0


def test_an_invalid_df_is_refused() -> None:
    consistent, efficient = _pair()
    with pytest.raises(ValueError, match="df"):
        ws.hausman(consistent, efficient, df=0)
