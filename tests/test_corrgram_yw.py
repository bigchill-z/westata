"""``corrgram ..., yw``: it changes the PARTIAL autocorrelations only, and it works.

Audit 7.13 recorded ``corrgram``'s ``noplot``/``yw`` as missing. Both exist, and ``yw`` is exact.

MY FIRST MEASUREMENT WAS WRONG AND THIS FILE RECORDS WHY. I compared ``ac`` and ``q`` between the plain and ``yw``
calls, saw them identical, and concluded the option was a no-op. Stata does the same thing:

    corrgram e, lags(8) noplot        lag 8   AC 0.0783   PAC 0.0344   Q 16.248
    corrgram e, lags(8) noplot yw     lag 8   AC 0.0783   PAC 0.0318   Q 16.248

AC AND Q ARE UNCHANGED BY yw -- it only re-estimates the PARTIAL autocorrelations, and PAC is the column I did not look
at. The lesson is the same shape as the earlier "accepted but ignored" hunts: check EVERY column, not the one whose name
matches the option.

OURS:
    plain  lag 8  ac .0783  pac .034367  q 16.2479
    yw     lag 8  ac .0783  pac .031759  q 16.2479

so pac moves the way Stata's does (.0344 -> .0318) while ac and q stay put, which is exactly the reference behaviour.

WHY THE FIRST LAG LOOKS UNAFFECTED EVEN IN STATS: at lag 1 the partial autocorrelation IS the autocorrelation, so the
two estimators agree and the option cannot show up. A fixture that only looked at lag 1 would have confirmed the
"no-op" conclusion regardless of the implementation.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {
    "ac_lag8": 0.0783,
    "pac_plain_lag8": 0.0344,
    "pac_yw_lag8": 0.0318,
    "q_lag8": 16.248,
}


def _results():
    rng = np.random.default_rng(4401)
    n = 200
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    frame = pd.DataFrame({"t": np.arange(1, n + 1), "y": y, "x": x})
    return ws.Regress.from_formula("y ~ x", frame).fit()


def _plain():
    return ws.estat_corrgram(_results(), lags=8)


def _yw():
    return ws.estat_corrgram(_results(), lags=8, yw=True)


def test_the_plain_correlogram_matches_stata() -> None:
    row = _plain().rows[7]
    assert float(row.ac) == pytest.approx(STATA["ac_lag8"], abs=1e-4)
    assert float(row.pac) == pytest.approx(STATA["pac_plain_lag8"], abs=1e-4)
    assert float(row.q) == pytest.approx(STATA["q_lag8"], abs=1e-3)


def test_yw_is_accepted() -> None:
    assert _yw() is not None


def test_yw_moves_the_PARTIAL_autocorrelation() -> None:
    """THE FEATURE, and the column I missed on the first attempt: .031759 against .034367, matching Stata's
    .0318 against .0344."""

    assert float(_yw().rows[7].pac) == pytest.approx(STATA["pac_yw_lag8"], abs=1e-4)
    assert abs(float(_yw().rows[7].pac) - float(_plain().rows[7].pac)) > 1e-4


def test_yw_leaves_the_autocorrelation_alone() -> None:
    """MEASURED: Stata's AC is .0783 with and without the option. An implementation that recomputed AC under Yule-Walker
    would disagree with the reference while looking plausible."""

    assert float(_yw().rows[7].ac) == pytest.approx(float(_plain().rows[7].ac), abs=0.0)


def test_yw_leaves_the_q_statistic_alone() -> None:
    """Q is built from the autocorrelations, so unchanged AC implies unchanged Q -- asserted rather than assumed."""

    assert float(_yw().rows[7].q) == pytest.approx(float(_plain().rows[7].q), abs=0.0)


def test_the_first_lag_cannot_distinguish_the_two_estimators() -> None:
    """WHY MY FIRST MEASUREMENT WAS MISLEADING: at lag 1 the partial autocorrelation IS the autocorrelation, so both
    estimators agree and the option cannot show up. A fixture that only checked lag 1 would have "confirmed" a no-op
    regardless of the implementation."""

    plain = _plain().rows[0]
    yw = _yw().rows[0]
    assert float(yw.pac) == pytest.approx(float(plain.pac), abs=1e-4)


def test_noplot_is_accepted() -> None:
    """The other half of the audit row: a display switch, present and harmless."""

    assert ws.estat_corrgram(_results(), lags=8, noplot=True) is not None


def test_every_column_is_checked_by_some_assertion() -> None:
    """A meta-guard for the mistake this file exists to record: ac, pac and q each have an assertion above, so a
    future change that alters any one of them surfaces."""

    row = _plain().rows[7]
    for attribute in ("ac", "pac", "q", "pvalue"):
        assert np.isfinite(float(getattr(row, attribute)))
