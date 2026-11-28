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

so a caller holding that frame cannot map the residuals back to rows. That is exactly the problem e(sample) exists to solve,
and the reason round 182 recorded this as a REAL gap rather than a cosmetic one.

WHY THESE TESTS ASSERT THE CURRENT BEHAVIOUR. Pinning a defect feels backwards, but the alternative is worse: without a test,
a future round could "fix" model_data's index in one of the twelve construction sites and silently change what every existing
caller sees, or believe the gap had already been closed. These tests make the current state explicit and will FAIL the moment
the behaviour changes, which is the correct trigger for updating them.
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


def test_the_result_exposes_no_esample_attribute() -> None:
    """THE GAP: there is no e(sample) equivalent to hand to a later command.

    If this starts failing because an ``esample`` attribute was added, that is good news -- delete this test and replace it
    with one asserting the mask's contents against the frame.
    """

    fitted = ws.Regress.from_formula("y ~ x", _labelled_frame(3)).fit()
    for name in ("esample", "sample", "sample_mask"):
        assert not hasattr(fitted, name), (
            f"{name!r} now exists on the result; the gap this module documents has been closed and these tests need "
            "rewriting to assert its contents"
        )


def test_model_data_loses_the_original_row_labels() -> None:
    """WHY THE GAP MATTERS: model_data is position-indexed, so residuals cannot be mapped back to rows.

    THIS IS THE MEASURED CONSEQUENCE, not an incidental implementation detail. A caller who ran the fit on a labelled frame
    has no supported way to ask "which rows did you use?", and both model_data and resid answer with 0..96 instead.
    """

    fitted = ws.Regress.from_formula("y ~ x", _labelled_frame(3)).fit()
    index = list(fitted.model_data.index)
    assert index[:3] == [0, 1, 2], (
        "model_data now carries the original labels -- good, but the twelve construction sites and every caller "
        "assuming positions need checking before this assertion is simply relaxed"
    )
    # and the labels the caller DOES hold are not recoverable from it
    assert "r3" not in index


def test_a_range_index_frame_hides_the_problem() -> None:
    """The gap only shows when the caller's index is not a RangeIndex, which is why it went unnoticed.

    With a default index the positions ARE the labels, so model_data's 0..96 happens to line up and everything looks fine.
    Recording both cases keeps the limitation visible instead of letting the convenient case stand in for the general one.
    """

    rng = np.random.default_rng(11)
    n = 100
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    frame = pd.DataFrame({"y": y, "x": x})
    frame.loc[:2, "y"] = np.nan
    fitted = ws.Regress.from_formula("y ~ x", frame).fit()

    assert int(fitted.nobs) == 97
    # positions coincide with labels here, so a caller "recovers" the sample by luck rather than by API
    assert list(fitted.model_data.index[:3]) == [0, 1, 2]
