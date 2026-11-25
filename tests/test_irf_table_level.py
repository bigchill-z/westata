"""``irf table`` level()/noci, and a pre-existing defect in the band path that they exposed.

Audit 7.14 recorded ``irf table``'s ``level()/noci/stderror`` as missing.

THE OPTIONS ARE THE SMALL PART. Adding them surfaced a defect that predates this round:

    ws.irf_table(ws.varbasic(frame, ["y1","y2"], lags=2), steps=4)
    ValueError: matmul: Input operand 1 has a mismatch in its core dimension 0
                (size 2 is different from 5)

``git stash`` reproduces it on the previous commit, so it is not caused by ``level``/``noci`` -- the numeric
``IrfTable`` accessor was BROKEN for any VAR with more than one equation, and no test covered it because all 265
IRF tests go through the rendering path instead.

TWO FAULTS IN ONE LINE:

1. ``gradient[offset:]`` sliced the wrong END. ``_companion`` ignores the constant rows, so their gradient entries
   are exactly zero; ``coefficients.ravel()`` puts the constant FIRST, so the lag entries are the LAST
   ``block.shape[0]`` of ``gradient``. Taking the head produced a size mismatch on the un-sliced version and, once
   that was fixed, a silently ZERO variance -- a zero-width band that looks like a computed interval.

2. The block from ``_coefficient_covariance`` is the design's LAG columns only (the constant is the design's last
   column and is excluded), so it is not the same width as the full parameter vector.

MEASURED effect of the fix on a bivariate VAR(1), response y1 to impulse y1, step 1:

    default (95%)   value -0.11817   [ -0.23078 , -0.00556 ]
    level(90)       value -0.11817   [ -0.21268 , -0.02367 ]
    level(99)       value -0.11817   [ -0.26617 ,  0.02982 ]
    noci            value -0.11817   [      nan ,      nan ]

which is the shape the options must have: the POINT does not move and the width is monotone in the level.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _varbasic(periods: int = 1):
    rng = np.random.default_rng(3)
    frame = pd.DataFrame({"y1": rng.normal(size=300), "y2": rng.normal(size=300)})
    return ws.varbasic(frame, ["y1", "y2"], lags=periods)


def _band(level=None, show_ci=True):
    table = ws.irf_table(_varbasic(), steps=3, level=level, show_ci=show_ci)
    response = table.responses[0]
    return response.values[1], response.lower[1], response.upper[1]


def test_the_numeric_accessor_no_longer_raises() -> None:
    """THE PRE-EXISTING DEFECT. This raised ValueError before the round, independently of level/noci."""

    assert ws.irf_table(_varbasic(), steps=3) is not None


def test_the_band_has_non_zero_width() -> None:
    """THE SECOND HALF OF THE DEFECT: once the size mismatch was fixed by taking the WRONG slice, the variance
    came out exactly zero and the band was a point. A zero-width interval is not a conservative answer -- it is a
    false claim of certainty."""

    _, lower, upper = _band()
    assert upper > lower


def test_level_is_accepted() -> None:
    """THE FEATURE: `level` was not a parameter."""

    assert _band(level=90) is not None


def test_noci_is_accepted() -> None:
    assert _band(show_ci=False) is not None


def test_the_point_estimate_does_not_move_with_the_level() -> None:
    """`level()` and `noci` are REPORTING options; a changed point would mean they leaked into the estimate."""

    values = {_band(level=level)[0] for level in (90, 95, 99)}
    values.add(_band(show_ci=False)[0])
    assert len(values) == 1


def test_the_width_is_monotone_in_the_level() -> None:
    """90% narrower than 95% narrower than 99%, which is the property that makes `level` meaningful rather than
    merely accepted."""

    def width(level):
        _, lower, upper = _band(level=level)
        return upper - lower

    assert width(90) < width(95) < width(99)


def test_noci_marks_the_band_as_absent() -> None:
    """NaN rather than zero-width: an equal band would render as an interval of no uncertainty."""

    _, lower, upper = _band(show_ci=False)
    assert np.isnan(lower)
    assert np.isnan(upper)


def test_the_default_is_the_95_percent_band() -> None:
    """`level=None` must reproduce the historical 95% output exactly, or every existing caller's numbers move."""

    default = _band()
    explicit = _band(level=95)
    assert default == explicit


def test_an_invalid_level_is_refused() -> None:
    """The shared bound from `_level.py`: Stata refuses anything outside [10, 99.99]."""

    with pytest.raises(ValueError, match="between 10 and 99.99"):
        _band(level=1.5)
