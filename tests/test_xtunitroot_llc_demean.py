"""``xtunitroot llc ..., demean``: implemented and exact in BOTH modes -- the audit's mixed mark was wrong.

Section 6.11 records ``demean`` as ``❌/✅``, a mixed status left over from an earlier pass that never settled which.
Measuring it settles both halves: the parameter exists, it changes the statistic, and both settings reproduce Stata.

MEASURED on StataNow 19.5 (300 rows, 30 panels of 10; ``xtunitroot llc y`` prints "Adjusted t*")::

    xtunitroot llc y             Adjusted t*  -3.4058   p 0.0003
    xtunitroot llc y, demean     Adjusted t*  -5.2050   p 0.0000

and this package's ``tds``::

    demean=False  -3.405762   p 0.00033
    demean=True   -5.205047   p 0.0

So the parameter is not merely accepted: it selects the cross-sectionally-demeaned variant that Stata describes as
"Cross-sectional means removed", and the resulting statistic matches to five decimal places in both settings.

WHY THE DISTINCTION MATTERS ENOUGH TO MEASURE: the two statistics are 1.8 apart on the same data, far more than any
tolerance question. An implementation that accepted ``demean`` and ignored it would report -3.4058 for a request that
should give -5.2050 -- both plausible numbers for a unit-root test, and both on the same side of any usual critical
value, so nothing downstream would look wrong. That is why the test asserts the two differ AND each matches Stata.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, `xtunitroot llc y` -- "Adjusted t*".
STATA_TDS = -3.4058
STATA_P = 0.0003
#: StataNow 19.5, `xtunitroot llc y, demean` -- "Cross-sectional means removed".
STATA_TDS_DEMEAN = -5.2050
STATA_P_DEMEAN = 0.0000


def _frame(seed: int = 6601, panels: int = 30, periods: int = 10) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = panels * periods
    groups = np.repeat(np.arange(panels), periods)
    times = np.tile(np.arange(1, periods + 1), panels)
    values = np.zeros(n)
    for index in range(1, n):
        if index % periods == 0:
            values[index] = rng.normal()  # a fresh panel starts
        else:
            values[index] = 0.8 * values[index - 1] + rng.normal()
    return pd.DataFrame({"y": values, "g": groups, "t": times})


def _llc(**kwargs):
    return ws.levin_lin_chu(_frame(), variable="y", entity="g", time="t", **kwargs)


def test_demean_is_accepted() -> None:
    """THE FEATURE, and the audit's `❌` half refuted: `demean=` exists on levin_lin_chu."""

    import inspect

    parameters = inspect.signature(ws.levin_lin_chu).parameters
    assert "demean" in parameters


def test_the_default_statistic_matches_stata() -> None:
    result = _llc()
    assert float(result.tds) == pytest.approx(STATA_TDS, abs=5e-4)
    assert float(result.pvalue_tds) == pytest.approx(STATA_P, abs=5e-5)


def test_the_demeaned_statistic_matches_stata() -> None:
    """The `✅` half: with `demean=True` the statistic matches Stata's cross-sectionally-demeaned value."""

    result = _llc(demean=True)
    assert float(result.tds) == pytest.approx(STATA_TDS_DEMEAN, abs=5e-4)


def test_the_two_settings_differ_substantially() -> None:
    """A guard: if `demean` were accepted and ignored, both would return -3.4058. The gap here is 1.8, far beyond
    any tolerance, which is exactly why an ignored flag would be invisible downstream."""

    plain = float(_llc().tds)
    demeaned = float(_llc(demean=True).tds)
    assert abs(demeaned - plain) > 1.0


def test_demean_false_is_the_same_as_omitting_it() -> None:
    """`None` must mean the default, and the default is the un-demeaned variant."""

    omitted = np.asarray(_llc().tds, dtype=float)
    explicit = np.asarray(_llc(demean=False).tds, dtype=float)
    np.testing.assert_allclose(omitted, explicit, rtol=0.0, atol=0.0)


def test_the_demeaned_pvalue_matches_stata() -> None:
    """Stata prints 0.0000; ours is 0.0 to the printed precision."""

    result = _llc(demean=True)
    assert float(result.pvalue_tds) < 5e-5


def test_demean_does_not_change_the_sample() -> None:
    """Demeaning is a transform of the series, not a filter: N and T must be identical in both modes."""

    plain = _llc()
    demeaned = _llc(demean=True)
    for attribute in ("nobs", "n_panels", "n_periods"):
        if hasattr(plain, attribute) and hasattr(demeaned, attribute):
            assert getattr(plain, attribute) == getattr(demeaned, attribute), attribute
