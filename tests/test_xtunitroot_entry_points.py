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
def test_the_class_refuses_but_names_the_function_that_works(kwargs, subject) -> None:
    """THE FIX: the message must route the caller somewhere useful."""

    values, codes, sizes = _arrays(_panel())
    with pytest.raises(UnsupportedError) as caught:
        ws.PanelUnitroot(values, codes, sizes, test="llc", **kwargs)
    message = str(caught.value)
    assert "levin_lin_chu" in message
    assert subject in message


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


def test_the_message_does_not_claim_the_feature_is_absent() -> None:
    """A refusal that says "not implemented" when another entry point has it sends the caller away from a
    working path. The wording now scopes the limitation to the class."""

    values, codes, sizes = _arrays(_panel())
    with pytest.raises(UnsupportedError) as caught:
        ws.PanelUnitroot(values, codes, sizes, test="llc", trend=True)
    message = str(caught.value)
    assert "not available through PanelUnitroot" in message
    assert "not implemented" not in message
