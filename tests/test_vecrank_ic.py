"""``vecrank ..., ic``: the information-criteria block, including WHERE the star goes.

Audit 7.11. Round 230 reproduced every number in this block and then stopped, because Stata puts its selection star on
rank 1 while the smallest SBIC is rank 2 -- and `e(rank)` is empty after `ic`, so the rule was not visible from e().

THE RULE IS IN THE READABLE ADO, in three separate pieces:

    __vecu.ado:1324  MKic     AIC = (-2*LL + 2*k)/T
                             SBIC = (-2*LL + ln(T)*k)/T
                             HQIC = (-2*LL + 2*ln(ln(T))*k)/T

    __vecu.ado:504-517        walk i = 1..cvcols, start at 1, update only on a STRICTLY smaller value

    __vecu.ado:575-578        k_cesbic = r_bic - 1
    vecrank.ado:323-332       star where e(k_cesbic) == rank

THE DECISIVE DETAIL IS ``cvcols``: it counts TRACE STATISTICS, i.e. ``equations - 1``. On a two-variable system only
ranks 0 and 1 have a trace statistic, so the walk never reaches the third SBIC (5.7584376) -- which is why the star sits
on rank 1 even though rank 2 has the smallest value. Walking all three entries gives rank 2 and does not match.

MEASURED on StataNow 19.5, 200 observations, two variables, lags(1):

    e(sbic) = 6.3408289  5.9331551  5.7584376
    e(hqic) = 6.3211262  5.8838984  5.6993294
    e(k_cesbic) = 1      e(k_cehqic) = 1

and the printed block carries the star on rank 1 for SBIC and HQIC, none on AIC.
"""

from __future__ import annotations

import numpy as np
import pytest

import westata as ws


def _data(seed: int = 4401, n: int = 200):
    rng = np.random.default_rng(seed)
    y1 = np.zeros(n)
    y2 = np.zeros(n)
    for t in range(1, n):
        y1[t] = 0.5 * y1[t - 1] + 0.2 * y2[t - 1] + rng.normal()
        y2[t] = 0.3 * y2[t - 1] + rng.normal()
    return np.column_stack([y1, y2])


def _block() -> "list[str]":
    return str(ws.vec_rank(_data(), lags=1, ic=True)).split("\n")


def test_ic_is_accepted() -> None:
    """THE FEATURE: the parameter did not exist."""

    assert ws.vec_rank(_data(), lags=1, ic=True) is not None


def test_the_block_is_appended_after_the_trace_table() -> None:
    lines = _block()
    assert "* selected rank" in lines
    assert any("SBIC" in line and "HQIC" in line and "AIC" in line for line in lines)


def test_the_sbic_values_match_stata() -> None:
    """MEASURED: 6.340829 / 5.933155 / 5.758438."""

    text = "\n".join(_block())
    for value in ("6.340829", "5.933155", "5.758438"):
        assert value in text


def test_the_hqic_values_match_stata() -> None:
    """MEASURED: 6.321126 / 5.883898 / 5.699329."""

    text = "\n".join(_block())
    for value in ("6.321126", "5.883898", "5.699329"):
        assert value in text


def test_the_aic_values_match_stata() -> None:
    """Stata drops trailing zeros in the information criteria."""

    text = "\n".join(_block())
    for value in ("6.30773", "5.850409", "5.659142"):
        assert value in text
    assert "6.307730" not in text


def test_the_star_is_on_the_row_stata_marks() -> None:
    """THE ASSERTION THAT CATCHES THE WRONG RULE: rank 1, not rank 2.

    `5.933155*` must appear and `5.758438*` must NOT. A walk over all three SBIC values -- the obvious implementation --
    would mark rank 2 and fail here, which is exactly how the `cvcols` bound was found.
    """

    text = "\n".join(_block())
    assert "5.933155*" in text
    assert "5.758438*" not in text


def test_the_hqic_star_is_on_rank_one_too() -> None:
    text = "\n".join(_block())
    assert "5.883898*" in text
    assert "5.699329*" not in text


def test_aic_carries_no_star() -> None:
    """Stata marks SBIC and HQIC only; an AIC star would be an invention."""

    text = "\n".join(_block())
    assert "6.30773*" not in text
    assert "5.850409*" not in text


def test_the_footnote_is_present() -> None:
    assert "* selected rank" in _block()


def test_the_trace_table_still_precedes_the_block() -> None:
    """`ic` appends rather than replaces: the trace statistics must still be printed."""

    text = str(ws.vec_rank(_data(), lags=1, ic=True))
    assert "137.0691" in text
    assert "Johansen tests for cointegration" in text


def test_ic_composes_with_notrace() -> None:
    text = str(ws.vec_rank(_data(), lags=1, ic=True, notrace=True))
    assert "Trace" not in text
    assert "SBIC" in text and "5.933155*" in text


def test_without_ic_no_block_is_printed() -> None:
    text = str(ws.vec_rank(_data(), lags=1))
    assert "SBIC" not in text
    assert "* selected rank" not in text
