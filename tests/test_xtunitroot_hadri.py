"""``xtunitroot hadri``: the Hadri LM panel unit-root test, transcribed from Stata's ado.

Audit 6.11 listed the Hadri test as missing (its ``kernel()`` option could not exist without it).

THE ADO WAS READ rather than the formula reconstructed: ``which xtunitroot`` gives the base ado directory, and
``xtunitroot.ado:40`` dispatches to ``_xturhadri``, whose ``__xturhadri.ado:100-129`` and ``:196-204`` hold

    sigmaesq = sum(e^2) / (N * (T - 1 - trend))
    LM       = sum(runsumsq) / (N * T^2) / sigmaesq
    Z        = sqrt(N) * (LM - mu) / sqrt(var)

with ``mu = 1/6``, ``var = 1/45`` and no trend (``1/15`` and ``11/6300`` with one).

THE DETAIL THAT COST TWO ROUNDS is ``runsumsq``. The ado builds it as

    gen double runsumsq = runsum^2
    by id: replace runsumsq = sum(runsumsq)
    by id: replace runsumsq = . if _n < _N

so only each panel's LAST row survives into ``summ runsumsq``, holding the within-panel cumulative sum of the squared
partial sums. Summing every row instead gives LM .34555134 where Stata gives .4274398 -- a 24% error that looked like a
formula mistake and was a loop-scope mistake.

VERIFIED against StataNow 19.5 on 25 units x 20 periods, all five intermediate quantities:

    sum(e^2)        512.29388
    sum(runsumsq)   4609.9957
    sigmaesq        1.07851343
    LM              .4274398
    z               8.7465969

The ``kernel()`` option of that test is still unimplemented; it needs a HAC variance in the denominator, which is a
separate piece of work.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _panel(seed: int = 4401, units: int = 25, periods: int = 20) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    for unit in range(1, units + 1):
        values = np.zeros(periods)
        for period in range(1, periods):
            values[period] = 0.5 * values[period - 1] + rng.normal()
        for period in range(1, periods + 1):
            rows.append((unit, period, values[period - 1]))
    return pd.DataFrame(rows, columns=["id", "t", "y"])


def _fit(**kwargs):
    frame = _panel()
    return ws.PanelUnitroot.from_formula(
        "y ~ 1", frame, entity="id", time="t", test="hadri", **kwargs
    ).fit()


def test_the_test_is_accepted() -> None:
    """THE FEATURE: test="hadri" used to raise UnsupportedError."""

    assert _fit() is not None


def test_z_matches_stata() -> None:
    """MEASURED: 8.7465969."""

    assert float(_fit().statistic) == pytest.approx(8.7465969, abs=1e-6)


def test_the_lm_matches_stata() -> None:
    """The statistic BEFORE the standardisation, which is where the loop-scope error showed up: .4274398 against the
    wrong .34555134."""

    assert _fit().details["lm"] == pytest.approx(0.4274398, abs=1e-6)


def test_sigma_squared_matches_stata() -> None:
    """1.07851343 = sum(e^2)/(N*(T-1))."""

    assert _fit().details["sigma_squared"] == pytest.approx(1.07851343, abs=1e-6)


def test_the_standardisation_constants_are_statas() -> None:
    """No trend: mu 1/6, var 1/45. With a trend these become 1/15 and 11/6300, which is why they are returned."""

    details = _fit().details
    assert details["mu"] == pytest.approx(1.0 / 6.0, rel=0)
    assert details["var"] == pytest.approx(1.0 / 45.0, rel=0)


def test_the_pvalue_is_the_upper_normal_tail() -> None:
    """Hadri's null is STATIONARITY, so a large z is evidence AGAINST the null: p = P(Z > z)."""

    result = _fit()
    from scipy import stats

    assert float(result.pvalue) == pytest.approx(
        float(stats.norm.sf(float(result.statistic))), abs=1e-12
    )
    assert float(result.pvalue) < 0.001


def test_the_counts_are_reported() -> None:
    details = _fit().details
    assert details["N_g"] == 25
    assert details["N_t"] == 20


def test_a_trend_changes_the_statistic_and_the_constants() -> None:
    """The trend enters BOTH the residual regression and the (mu, var) pair, so the statistic must move and the
    returned constants must change to 1/15 and 11/6300."""

    with_trend = _fit(trend=True)
    without = _fit()
    assert with_trend.details["mu"] == pytest.approx(1.0 / 15.0, rel=0)
    assert with_trend.details["var"] == pytest.approx(11.0 / 6300.0, rel=0)
    assert abs(float(with_trend.statistic) - float(without.statistic)) > 1e-6


def test_an_unbalanced_panel_is_refused() -> None:
    """Stata raises "Hadri LM test requires strongly balanced data"; so does this."""

    frame = _panel().drop(index=0)
    with pytest.raises(Exception, match="balanced|length"):
        ws.PanelUnitroot.from_formula(
            "y ~ 1", frame, entity="id", time="t", test="hadri"
        ).fit()


def test_ips_still_works_after_the_dispatch_change() -> None:
    """The dispatch now branches on three tests; the other two must be untouched."""

    frame = _panel(units=10, periods=9)
    assert (
        ws.PanelUnitroot.from_formula(
            "y ~ 1", frame, entity="id", time="t", test="ips"
        ).fit()
        is not None
    )
