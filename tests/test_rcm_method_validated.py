"""``rcm(..., method=)`` was stored and never read; it is now validated.

THE DEFECT, measured on a 10-unit x 20-period panel:

    method="forward"         att 0.26382515
    method="lasso"           att 0.26382515
    method="totally_bogus"   att 0.26382515

Three different values, one identical answer -- because nothing in ``_rcm_impl`` consulted ``method``. A caller who asked
for lasso received the forward-search estimate with no way to tell.

WHY REFUSING IS THE RIGHT FIX RATHER THAN A STOPGAP: Stata's lasso answer differs materially from the forward search.
MEASURED on StataNow 19.5 with the same panel, ``rcm y x, trunit(1) trperiod(11)``:

    default (forward/ols)               att .24171544
    method(lasso)                       att .58500067
    method(lasso) estimate(lasso)       att .42142262

So returning the forward-search number under the name "lasso" would be off by more than a factor of two. That is the
accepted-and-silently-wrong shape this project treats as its worst class, and it is worse here than a plain gap because
the caller sees a plausible number.

ROUND 243's RELATED CORRECTION: ``estimate(lasso)`` is not a standalone option -- Stata rejects it with "estimate(lasso)
is only suitable for method(lasso)". The audit had recorded that rejection as "the lasso path is extremely slow",
which is why no target value existed for several rounds.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError


def _frame(seed: int = 4401) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    for unit in range(1, 11):
        effect = rng.normal() * 0.3
        for period in range(1, 21):
            rows.append((unit, period, effect, rng.normal()))
    frame = pd.DataFrame(rows, columns=["unit", "t", "a", "x"])
    frame["y"] = (
        1.0
        + 0.5 * ((frame["unit"] == 1) & (frame["t"] >= 11))
        + 0.4 * frame["x"]
        + frame["a"]
        + rng.normal(size=len(frame)) * 0.2
    )
    return frame


def _fit(method: str = "forward"):
    return ws.Rcm.from_variables(
        outcome="y",
        data=_frame(),
        predictors=["x"],
        unit="unit",
        time="t",
        treated_unit=1,
        treatment_period=11,
        method=method,
    ).fit()


def test_forward_still_works() -> None:
    """The implemented path must be untouched."""

    assert np.isfinite(float(_fit("forward").att))


def test_lasso_is_refused() -> None:
    """THE FIX: this used to return the forward-search answer silently."""

    with pytest.raises(UnsupportedError, match="method='lasso'"):
        _fit("lasso")


def test_an_unknown_method_is_refused_too() -> None:
    """Before the fix this was indistinguishable from forward."""

    with pytest.raises(UnsupportedError, match="totally_bogus"):
        _fit("totally_bogus")


def test_the_refusal_names_the_measured_difference() -> None:
    """A refusal without the size of the discrepancy invites someone to "just map it to forward"."""

    with pytest.raises(UnsupportedError) as caught:
        _fit("lasso")
    text = str(caught.value)
    assert ".58500067" in text
    assert ".24171544" in text


def test_the_refusal_says_only_forward_is_available() -> None:
    with pytest.raises(UnsupportedError, match="only 'forward' is"):
        _fit("lasso")


def test_a_method_that_collapses_to_forward_by_name_does_not() -> None:
    """Guards against a future 'lasso' that quietly delegates: the point estimate must not be the forward one."""

    forward = float(_fit("forward").att)
    with pytest.raises(UnsupportedError):
        _fit("lasso")
    # the forward value is unchanged, and lasso never returned it
    assert float(_fit("forward").att) == pytest.approx(forward, abs=1e-12)


def test_criterion_is_still_validated() -> None:
    """The neighbouring argument already had this treatment; method was the one that slipped through."""

    with pytest.raises(Exception):
        ws.Rcm.from_variables(
            outcome="y",
            data=_frame(),
            predictors=["x"],
            unit="unit",
            time="t",
            treated_unit=1,
            treatment_period=11,
            criterion="not_a_criterion",
        ).fit()
