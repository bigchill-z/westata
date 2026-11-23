"""``xtunitroot``: `levin_lin_chu` implements trend/noconstant/demean, `PanelUnitroot` does not.

The audit table recorded this as "class raises, helper supports" and left it there. It is an accurate
description of an inconsistency rather than a missing capability, so the fix is to make the refusal point at
the thing that works rather than to force the class to duplicate a path its internals cannot support.

MEASURED on a 20x25 panel, `levin_lin_chu`:

    (default)             tds  -6.915940
    trend=True            tds  -6.181466
    constant=False         tds  -7.468064
    trend=True, const False tds -15.821726

Four distinct statistics, so the deterministic specification genuinely reaches the estimator -- it carries the
model-1/2/3 adjustment tables at `xtunitroot_llc.py:55-88`.

``PanelUnitroot._llc`` and ``._adf_t`` build their regressors with ``np.ones(...)``, so the constant is baked
into the Dickey-Fuller design. Adding a trend there is a rewrite of that path, not a parameter pass-through.
The refusal is therefore correct; what was wrong was a message implying the capability did not exist in the
package at all.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError


def _panel(seed: int = 5501, entities: int = 20, periods: int = 25) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    for entity in range(entities):
        for period in range(periods):
            rows.append(
                {
                    "e": entity,
                    "t": period + 1,
                    "y": 0.05 * period + rng.normal() + rng.normal() * 0.3,
                }
            )
    return pd.DataFrame(rows)


def _arrays(frame: pd.DataFrame):
    values = frame["y"].to_numpy(dtype=float)
    codes = frame["e"].to_numpy(dtype=int)
    sizes = np.full(codes.size, frame["t"].nunique(), dtype=int)
    return values, codes, sizes


#: The class refuses `noconstant=` (Stata's spelling), NOT `constant=False` -- that is the standalone
#: function's keyword. Passing the wrong one would exercise a TypeError rather than the guard.
@pytest.mark.parametrize(
    "kwargs,subject",
    [
        ({"trend": True}, "trend"),
        ({"noconstant": True}, "noconstant"),
        ({"demean": True}, "demean"),
    ],
)
def test_the_class_now_honours_what_it_used_to_route_away(kwargs, subject) -> None:
    """UPDATED BY ROUND 189. These three used to REFUSE with a message pointing at `levin_lin_chu()`.

    The message was accurate but the refusal was a WIRING gap: the class dropped the flags `from_formula`
    forwarded even though `levin_lin_chu()` implements all three and the two paths agree to 1e-9 on the shared
    default. `_llc` now delegates for the trend and no-constant models and demeans inline, so the class returns a
    finite statistic instead of raising.
    """

    values, codes, sizes = _arrays(_panel())
    result = ws.PanelUnitroot(values, codes, sizes, test="llc", **kwargs).fit()
    assert np.isfinite(float(result.statistic)), subject


@pytest.mark.parametrize(
    "kwargs",
    [
        {},
        {"trend": True},
        {"constant": False},
        {"trend": True, "constant": False},
    ],
)
def test_the_standalone_function_accepts_each_specification(kwargs) -> None:
    result = ws.levin_lin_chu(
        _panel(), variable="y", entity="e", time="t", **kwargs
    )
    assert np.isfinite(float(result.tds))


def test_the_four_specifications_give_four_different_statistics() -> None:
    """THE ASSERTION THAT PROVES THE OPTIONS REACH THE ESTIMATOR. Before this measurement I could not tell
    `trend` from a silently dropped parameter."""

    frame = _panel()
    statistics = []
    for kwargs in (
        {},
        {"trend": True},
        {"constant": False},
        {"trend": True, "constant": False},
    ):
        result = ws.levin_lin_chu(
            frame, variable="y", entity="e", time="t", **kwargs
        )
        statistics.append(round(float(result.tds), 6))
    assert len(set(statistics)) == 4


def test_demean_is_accepted_by_the_standalone_function() -> None:
    result = ws.levin_lin_chu(
        _panel(), variable="y", entity="e", time="t", demean=True
    )
    assert np.isfinite(float(result.tds))


def test_the_default_class_path_still_runs() -> None:
    """The refusals must not have broken the supported path."""

    values, codes, sizes = _arrays(_panel())
    result = ws.PanelUnitroot(values, codes, sizes, test="llc").fit()
    assert result is not None


def test_the_class_and_the_function_now_agree() -> None:
    """UPDATED BY ROUND 189. This test used to check that the refusal's WORDING scoped the limitation to the
    class rather than claiming the feature was absent.

    That distinction has become moot: the class no longer refuses, so the two entry points now produce the SAME
    statistic for the same specification. Asserting the agreement is the stronger form of what this test was
    protecting -- a caller routed from the class to the function gets an identical answer from either.
    """

    values, codes, sizes = _arrays(_panel())
    by_class = ws.PanelUnitroot(values, codes, sizes, test="llc", trend=True).fit()
    by_function = ws.levin_lin_chu(
        _panel(), variable="y", entity="e", time="t", trend=True
    )
    assert float(by_class.statistic) == pytest.approx(float(by_function.tds), rel=1e-9)
