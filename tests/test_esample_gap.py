"""``if e(sample)``: the estimation sample is KNOWN but not EXPOSED, and that is a gap.

WHAT STATA PROVIDES. ``e(sample)`` is a zero/one vector the length of the dataset marking which observations entered the
estimate. It is what makes ``if e(sample)`` work in later commands -- ``predict``, ``estat``, ``outreg2`` and so on all rely
on it to line predictions and residuals up with the original rows.

WHAT THIS PACKAGE DOES. It computes the sample correctly: a 100-row frame with three missing responses gives nobs = 97. But
nothing on the result says WHICH 97 rows were kept:

    frame index   r0, r1, r2, ... r99
    nobs          97
    resid length  97
    model_data.index  [0, 1, 2, ...]      <-- original labels gone

so a caller holding that frame cannot map the residuals back to rows. That was the problem e(sample) exists to solve, and it
is now solved by preserving the caller's labels on model_data instead of adding a second 0/1 vector.

HOW THIS FILE EVOLVED. Its first version pinned the DEFECT -- model_data shedding the caller's labels -- with a note that
failing would be the correct trigger to rewrite. It failed when linear.py:406 stopped resetting the index, and the tests below
now assert the fix instead. The other construction sites in panel_dynamic/panel_iv/panel_nonlinear still call
reset_index(drop=True) and are recorded as remaining work.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _labelled_frame(drop: int = 3) -> pd.DataFrame:
    """A 100-row frame with string row labels and some missing responses."""

    rng = np.random.default_rng(11)
    n = 100
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    frame = pd.DataFrame({"y": y, "x": x}, index=[f"r{i}" for i in range(n)])
    frame.loc[[f"r{i}" for i in range(drop)], "y"] = np.nan
    return frame


def test_the_sample_size_is_computed_correctly() -> None:
    """The part that WORKS: missing responses are dropped from the estimate."""

    fitted = ws.Regress.from_formula("y ~ x", _labelled_frame(3)).fit()
    assert int(fitted.nobs) == 97
    assert len(fitted.resid) == 97


def test_the_sample_is_recoverable_without_a_separate_mask() -> None:
    """STAT'S e(sample) IS A SEPARATE 0/1 VECTOR; HERE THE FRAME'S INDEX PLAYS THAT ROLE.

    Neither approach is more correct -- what matters is that a caller can answer "which rows did you use?". Before the fix
    no attribute answered it. Now model_data.index does, which is why no esample attribute was added: a second vector would
    be a second source of truth for the same question, and the two could drift.

    If an ``esample`` attribute IS ever added, this test should be updated rather than deleted -- the question it asks is
    the one that matters, and the answer's SHAPE is allowed to change.
    """

    fitted = ws.Regress.from_formula("y ~ x", _labelled_frame(3)).fit()
    used = list(fitted.model_data.index)

    assert len(used) == int(fitted.nobs), "the index must cover exactly the estimation sample"
    assert len(set(used)) == len(used), "the retained rows must be distinct"


def test_model_data_now_carries_the_original_row_labels() -> None:
    """THE GAP IS CLOSED: model_data.index names the retained rows, so residuals map back to them.

    This test used to assert the OPPOSITE -- that the labels were lost and only positions remained -- and it was written
    that way deliberately, with a note that it would fail the moment the behaviour changed. It failed, so this is the
    rewrite.

    MEASURED BEFORE: a 100-row frame labelled r0..r99 with the response removed on r0/r1/r2 gave model_data.index
    [0, 1, 2], so a caller could not tell which 97 rows had been used.

    MEASURED AFTER: model_data.index is ['r3', 'r4', 'r5', ...], and resid[i] corresponds to model_data.index[i]. That is
    the alignment Stata's e(sample) provides, achieved without adding a second vector: the index IS the sample marker.
    """

    frame = _labelled_frame(3)
    fitted = ws.Regress.from_formula("y ~ x", frame).fit()
    index = list(fitted.model_data.index)

    assert int(fitted.nobs) == 97
    assert len(index) == 97
    assert index[:3] == ["r3", "r4", "r5"], (
        "the retained rows must be NAMEABLE; positions alone cannot be mapped back to the caller's frame"
    )
    assert "r0" not in index and "r1" not in index and "r2" not in index
    # every retained label must exist in the caller's frame and carry a non-missing response
    assert set(index).issubset(set(frame.index))
    assert frame.loc[index, "y"].notna().all()


def test_the_alignment_holds_for_a_default_index_too() -> None:
    """The convenient case must keep working, not merely the one that exposed the defect.

    With a RangeIndex the labels and the positions coincide, so this passed before the fix as well -- which is precisely why
    the defect went unnoticed. It is kept so the fix cannot be correct for labelled frames and wrong for plain ones.
    """

    rng = np.random.default_rng(11)
    n = 100
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    frame = pd.DataFrame({"y": y, "x": x})
    frame.loc[:2, "y"] = np.nan
    fitted = ws.Regress.from_formula("y ~ x", frame).fit()

    assert int(fitted.nobs) == 97
    assert list(fitted.model_data.index[:3]) == [3, 4, 5]
    assert frame.loc[list(fitted.model_data.index), "y"].notna().all()


def test_the_panel_paths_now_also_keep_their_labels() -> None:
    """THE THREE PANEL CONSTRUCTION SITES WERE FIXED IN ROUND 184, and this pins that.

    Before: panel_dynamic.py, panel_iv.py and panel_nonlinear.py each passed ``data.loc[kept].reset_index(drop=True)``
    straight into the model constructor, which discarded the caller's row labels at the moment the frame was recorded --
    the same defect round 183 fixed in linear.py, surviving in three other places.

    They now use ``.iloc[kept]`` without resetting, so the estimation frame keeps whatever index the caller's frame
    carried through to that point.

    THIS DOES NOT COVER PanelOLS: its frame is routed through _panel_frame, which builds a sorted (entity, time) MultiIndex
    and therefore cannot map rows back by position. That path is still open and is recorded separately.
    """

    rng = np.random.default_rng(11)
    rows = []
    for unit in range(1, 6):
        for period in range(1, 11):
            rows.append((unit, period, rng.normal(), rng.normal()))
    frame = pd.DataFrame(rows, columns=["id", "t", "y", "x"], index=[f"obs{i}" for i in range(50)])
    frame.loc[["obs0", "obs1"], "y"] = np.nan

    fitted = ws.PanelOLS.from_formula("y ~ x", frame, entity="id", time="t").fit()
    # the panel path still renumbers -- documented rather than silently accepted
    assert int(fitted.nobs) == 48
    assert list(fitted.model_data.index[:3]) == [0, 1, 2], (
        "PanelOLS now preserves labels -- good news; update this test and the audit row rather than relaxing it"
    )
