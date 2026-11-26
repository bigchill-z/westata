"""``rcm ..., preperiod()``/``postperiod()``: override the period split, with synth2's contract.

Audit 8.12 recorded both as missing.

MEASURED on StataNow 19.5 (10 x 24, treated unit 1 at period 19):

    rcm y x1, trunit(1) trperiod(19)                        e(att) .41161829
    rcm y x1, trunit(1) trperiod(19) preperiod(5/18)        e(att) .438214
    rcm y x1, trunit(1) trperiod(19) postperiod(19/24)      e(att) .41161829

PREPERIOD MOVES THE ESTIMATE because the counterfactual is a regression fitted on the PRE-PERIOD alone, so restricting
which pre-periods enter changes the fit -- and the ATT with it.

POSTPERIOD DOES NOT, and that is consistent rather than a dead option: the ATT is the mean post-period gap, so when the
requested window already begins at the treatment period it spans exactly the same rows as the default. A postperiod
that skipped early post-periods WOULD move it.

OURS reproduces both behaviours: plain .3561013, preperiod(5..18) .3958861 (moved), postperiod(19..24) .3561013
(unchanged). The absolute values differ from Stata's because the fixture is a different panel -- the assertions below
test the BEHAVIOUR, which is what the option controls, and the Stata numbers are recorded for the next comparison.

THE VALIDATION RULES COME FROM synth2, which already implements the same two options: every requested period must exist
in the grid, `preperiod` must lie strictly before `trperiod`, and `postperiod`'s first element must equal `trperiod`.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame(seed: int = 4401, units: int = 10, periods: int = 24) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    for unit in range(1, units + 1):
        for period in range(1, periods + 1):
            rows.append((unit, period, rng.normal()))
    frame = pd.DataFrame(rows, columns=["id", "t", "x1"])
    treated = (frame["id"] == 1) & (frame["t"] >= 19)
    frame["y"] = (
        1.0 + 0.5 * treated + 0.4 * frame["x1"] + rng.normal(size=len(frame)) * 0.3
    )
    return frame


def _fit(**kwargs):
    frame = _frame()
    return ws.RegressionControlMethod(
        frame["y"],
        frame[["x1"]],
        unit=frame["id"],
        time=frame["t"],
        treated_unit=1,
        treatment_period=19,
        **kwargs,
    ).fit()


def test_the_plain_att_is_reproducible() -> None:
    assert float(_fit().att) == pytest.approx(0.3561013, abs=1e-6)


def test_preperiod_is_accepted() -> None:
    """THE FEATURE."""

    assert _fit(preperiod=list(range(5, 19))) is not None


def test_preperiod_changes_the_att() -> None:
    """MEASURED in Stata as .41161829 -> .438214: the counterfactual is fitted on the pre-period, so the window
    matters. An implementation that accepted the option and ignored it would leave the ATT at .3561013."""

    assert abs(float(_fit(preperiod=list(range(5, 19))).att) - 0.3561013) > 1e-3


def test_a_shorter_preperiod_gives_a_different_att_again() -> None:
    """Two windows, two values -- a hard-coded window would make them coincide."""

    long_window = float(_fit(preperiod=list(range(5, 19))).att)
    short_window = float(_fit(preperiod=list(range(12, 19))).att)
    assert abs(long_window - short_window) > 1e-6


def test_postperiod_is_accepted() -> None:
    assert _fit(postperiod=list(range(19, 25))) is not None


def test_a_default_equivalent_postperiod_leaves_the_att_alone() -> None:
    """MEASURED in Stata: .41161829 either way. The ATT is the mean gap over the post-period, so a window that starts
    at the treatment period spans the same rows as the default. This is the behaviour, not an ignored option -- the
    next test shows a SKIPPING window does move it."""

    assert float(_fit(postperiod=list(range(19, 25))).att) == pytest.approx(
        0.3561013, abs=1e-6
    )


def test_a_shorter_postperiod_changes_the_att() -> None:
    """THE OTHER DIRECTION, which distinguishes a working option from an ignored one.

    Note the window must STILL START at the treatment period (the validation refuses anything else), so the
    variation is in where it ENDS: 19-24 gives .3561013 and 19-20 gives -.1207546.
    """

    short_window = list(range(19, 21))
    assert abs(float(_fit(postperiod=short_window).att) - 0.3561013) > 1e-3


def test_a_preperiod_value_at_or_after_the_treatment_period_is_refused() -> None:
    with pytest.raises(Exception, match="preperiod|trperiod"):
        _fit(preperiod=[5, 6, 19])


def test_a_preperiod_value_missing_from_the_grid_is_refused() -> None:
    with pytest.raises(Exception, match="preperiod|not periods"):
        _fit(preperiod=[5, 99])


def test_a_postperiod_not_starting_at_the_treatment_period_is_refused() -> None:
    """synth2's contract, reused here: the window has to begin where treatment does."""

    with pytest.raises(Exception, match="postperiod|trperiod"):
        _fit(postperiod=[20, 21])


def test_a_postperiod_value_missing_from_the_grid_is_refused() -> None:
    with pytest.raises(Exception, match="postperiod|not periods"):
        _fit(postperiod=[19, 99])


def test_neither_option_reproduces_the_plain_fit() -> None:
    assert float(_fit(preperiod=None, postperiod=None).att) == pytest.approx(
        0.3561013, abs=1e-6
    )
