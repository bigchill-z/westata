"""``ologit ..., offset()``: the option no longer CRASHES, but it still does not move the estimates.

TWO SEPARATE FACTS, and the second is a recorded gap rather than a feature.

**Fixed here.** `_Ordered._make_sm_model` built its backend through

    lambda y, x: OrderedModel(y, x, distr=self._distribution)

while `_weighted` passes `offset=` (and `exposure=`) as keyword arguments to the factory. So `ologit`
ACCEPTED the option -- it had been in the signature for a long time -- and then died with

    TypeError: <lambda>() got an unexpected keyword argument 'offset'

The factory now takes ``**kw`` and forwards it. Stata's own behaviour, MEASURED on StataNow 19.5
(400 rows, 3 categories)::

    ologit y x              b 0.94376917  -0.85709450   0.72415240
    ologit y x, offset(off) b 0.93871125  -0.86125037   0.76101251

**Still open.** Those two rows differ, and ours returns the FIRST of them for both calls. The reason is
that the shift reaches only the starting backend fit: `_Ordered.fit` then runs exact Newton steps
(`_newton_polish`) on analytic derivatives that never read `self._offset`, so the polished optimum is the
no-offset one. tests below pin the fixed half and the open half separately, so a future fix cannot
silently change what is already asserted.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5.
STATA_BASE = [0.94376917, -0.85709450, 0.72415240]
STATA_WITH_OFFSET = [0.93871125, -0.86125037, 0.76101251]


def _frame(seed: int = 6601) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 400
    x = rng.normal(size=n)
    shift = rng.normal(size=n) * 0.3
    latent = 0.6 * x + shift + rng.normal(size=n)
    y = (np.digitize(latent, [-0.5, 0.5]) + 1).astype(float)
    return pd.DataFrame({"y": y, "x": x, "off": shift})


def test_the_offset_no_longer_crashes() -> None:
    """THE REGRESSION: this raised TypeError before the factory accepted **kw."""

    result = ws.OrderedLogit.from_formula("y ~ x", _frame(), offset="off").fit()
    assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))


def test_the_plain_fit_matches_stata() -> None:
    result = ws.OrderedLogit.from_formula("y ~ x", _frame()).fit()
    np.testing.assert_allclose(
        np.asarray(result.params, dtype=float), STATA_BASE, rtol=1e-8
    )


def test_the_offset_is_recorded_on_the_model() -> None:
    """The shift is stored even though the polished optimum ignores it -- that distinction is the
    difference between "not wired" and "wired into one stage only"."""

    frame = _frame()
    model = ws.OrderedLogit.from_formula("y ~ x", frame, offset="off")
    assert getattr(model, "_offset", None) is not None
    np.testing.assert_allclose(
        np.asarray(model._offset, dtype=float),
        frame["off"].to_numpy(),
        rtol=1e-12,
    )


def test_the_offset_is_not_yet_reflected_in_the_estimates() -> None:
    """PINNING THE OPEN GAP. Stata's two rows differ (STATA_WITH_OFFSET against STATA_BASE); ours does
    not, because `_newton_polish` optimises analytic derivatives that ignore `_offset`.

    This is asserted as EQUALITY ON PURPOSE: when the Newton path starts honouring the shift, this test
    fails, which is exactly when the row in the audit table and this docstring need updating.
    """

    plain = np.asarray(
        ws.OrderedLogit.from_formula("y ~ x", _frame()).fit().params, dtype=float
    )
    shifted = np.asarray(
        ws.OrderedLogit.from_formula("y ~ x", _frame(), offset="off").fit().params,
        dtype=float,
    )
    np.testing.assert_allclose(shifted, plain, rtol=1e-10)
    # And Stata's own two answers are NOT equal, so this is a real gap and not a modelling choice.
    assert not np.allclose(STATA_BASE, STATA_WITH_OFFSET, rtol=1e-6)
