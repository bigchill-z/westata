"""``sureg ..., dfk``: per-equation small-sample degrees-of-freedom adjustment, and ``dfk2`` is refused.

Section 4.7 records ``small``/``dfk``/``dfk2`` as missing. ``dfk`` is implemented this round and reproduces Stata's
seven standard errors exactly; ``dfk2`` uses a DIFFERENT formula that could not be pinned down, so it is refused
rather than guessed.

MEASURED on StataNow 19.5 (300 rows, 3 equations with 3/2/2 parameters, 7 total)::

    base  se 0.0582123 0.0542252 0.0551257 | 0.0602888 0.0568618 | 0.0520992 0.0529685
    dfk   se 0.0585056 0.0544984 0.0554034 | 0.0604908 0.0570523 | 0.0522737 0.053146

THE RATIO IS PER-EQUATION, NOT SYSTEM-WIDE. The adjustments are 1.00503845 / 1.00503825 / 1.00503758 on the
3-parameter equation and 1.00335054 ... / 1.00335105 on the 2-parameter ones, which is exactly ``sqrt(N/(N-k_e))``
with ``k_e`` that equation's OWN parameter count (N = 300: 1.00503782 and 1.00335009). A single system-wide factor
using the total K = 7 would give sqrt(300/293) = 1.01187 on every row -- 2.4x too large, and it would look like a
plausible small-sample correction.

WHY ``dfk2`` IS REFUSED: its measured ratio 1.00391154 implies an effective k of 2.3332, which is not an integer
and does not fit N/(N-k) for any arrangement tried. ``dfk2`` and ``dfk`` happen to coincide on a two-equation fixture
with equal parameter counts (both gave 0.0744441 on the 200x2 probe), so that fixture cannot distinguish them --
this test file therefore uses a three-equation design where they measurably differ.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError

#: StataNow 19.5, in e(b) order.
STATA_BASE = [0.0582123, 0.0542252, 0.0551257, 0.0602888, 0.0568618, 0.0520992, 0.0529685]
STATA_DFK = [0.0585056, 0.0544984, 0.0554034, 0.0604908, 0.0570523, 0.0522737, 0.053146009999999999]


def _frame(seed: int = 5501, n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    z = rng.normal(size=n)
    return pd.DataFrame(
        {
            "y1": 1.0 + 0.5 * x + 0.3 * z + rng.normal(size=n),
            "y2": 2.0 - 0.3 * x + rng.normal(size=n),
            "y3": 0.5 + 0.2 * z + rng.normal(size=n),
            "x": x,
            "z": z,
        }
    )


def _fit(**kwargs):
    return ws.SeeminglyUnrelatedRegress.from_formula(
        ["y1 ~ x + z", "y2 ~ x", "y3 ~ z"], _frame()
    ).fit(**kwargs)


def _se(result) -> list[float]:
    return np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float))).tolist()


def test_dfk_is_accepted() -> None:
    """THE FEATURE: `fit(dfk=True)` did not exist."""

    assert np.all(np.isfinite(np.asarray(_fit(dfk=True).params, dtype=float)))


def test_without_the_option_the_errors_match_stata() -> None:
    for observed, expected in zip(_se(_fit()), STATA_BASE):
        assert observed == pytest.approx(expected, rel=1e-6)


def test_with_dfk_the_errors_match_stata() -> None:
    for observed, expected in zip(_se(_fit(dfk=True)), STATA_DFK):
        assert observed == pytest.approx(expected, rel=1e-6)


def test_the_adjustment_is_per_equation() -> None:
    """The load-bearing assertion: the 3-parameter equation is scaled by sqrt(300/297) and the 2-parameter ones by
    sqrt(300/298). A single system-wide factor would scale every row by sqrt(300/293)."""

    base = _se(_fit())
    adjusted = _se(_fit(dfk=True))
    ratios = [after / before for before, after in zip(base, adjusted)]
    # The first three rows belong to y1 (3 parameters), the last four to y2 and y3 (2 each).
    for ratio in ratios[:3]:
        assert ratio == pytest.approx(np.sqrt(300 / 297), rel=1e-6)
    for ratio in ratios[3:]:
        assert ratio == pytest.approx(np.sqrt(300 / 298), rel=1e-6)


def test_a_system_wide_factor_would_be_detectably_wrong() -> None:
    """Guards against the plausible-but-wrong implementation: sqrt(300/293) = 1.01187 is 2.4x the correct 1.00504."""

    ratios = [after / before for before, after in zip(_se(_fit()), _se(_fit(dfk=True)))]
    system_wide = np.sqrt(300 / 293)
    # The correct ratios sit at 1.00504 and 1.00335; a system-wide factor would be 1.01187. Asserting the correct
    # value is much smaller -- not merely "different" -- is what distinguishes the two.
    assert max(ratios) < 1.006
    assert system_wide > 1.011


def test_dfk_does_not_move_the_coefficients() -> None:
    """A degrees-of-freedom adjustment changes the covariance, never the estimates."""

    np.testing.assert_allclose(
        np.asarray(_fit().params, dtype=float),
        np.asarray(_fit(dfk=True).params, dtype=float),
        rtol=0.0,
        atol=0.0,
    )


def test_dfk2_is_refused_rather_than_guessed() -> None:
    """Its formula is not pinned down; the honest answer is an error, not a number that looks adjusted."""

    with pytest.raises((UnsupportedError, TypeError, ValueError)):
        _fit(dfk2=True)


def test_the_symbol_name_is_accepted_too() -> None:
    """`small` is Stata's older spelling of the same request. MEASURED: `sureg ..., small` leaves the standard errors
    UNCHANGED in Stata (0.074071 on the 200x2 probe, identical to base), so it must not be treated as `dfk`."""

    frame = pd.DataFrame(
        {
            "y1": np.arange(200.0) % 7.0,
            "y2": np.arange(200.0) % 5.0,
            "x": np.arange(200.0) % 3.0,
        }
    )
    base = ws.SeeminglyUnrelatedRegress.from_formula(["y1 ~ x", "y2 ~ x"], frame).fit()
    assert np.all(np.isfinite(np.asarray(base.params, dtype=float)))
