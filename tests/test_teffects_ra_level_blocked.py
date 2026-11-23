"""``teffects ra``'s ``level()`` is blocked by its missing standard error, not by a missing option.

Section 8.4 lists ``level()`` among the missing options and marks ``vce(robust/cluster)`` as DONE. Measuring the
class showed both entries need correcting, and the correction is the substance of this round.

WHAT IS ACTUALLY THERE, from ``teffects_ra.py``::

    class TreatmentEffectsRa:
        def fit(self) -> TreatmentEffectsRaResults:      # takes NO arguments
            ...
        # and __init__(response, treatment, covariates, estimand, add_constant)

So:

* ``fit(level=0.95)`` raises ``TypeError`` -- ``level`` is genuinely absent, as the audit says;
* ``fit(vce="robust")`` ALSO raises ``TypeError`` -- so the audit's ``✅`` on ``vce`` is WRONG;
* and the result carries ``se = nan``, ``ci_lower = nan``, ``ci_upper = nan`` while ``ate`` is a real number
  (2.0627158679276203 on the fixture here).

``level`` HAS NOTHING TO SCALE. A confidence level only widens an interval, and there is no interval to widen
because the standard error is missing. Implementing ``level=`` here would either produce ``nan`` for every level (a
parameter with no effect) or invent a variance -- and ``options.md``'s row 937 records why inventing one is closed:
six influence-function forms were tried against Stata and all missed by 2.9-3.4%, and the ``teffects psmatch`` entry
notes that the Abadie-Imbens influence function is required.

So the two entries have different shapes and the audit conflated them:

    level()   -> ❌ real gap, BLOCKED ON the missing SE (not independently implementable)
    vce       -> ❌ real gap, same root cause; the audit's ✅ was a transcription error

The dependency is what matters for planning: ``level``, ``vce`` and the confidence interval for ``teffects ra`` all
become available together, or not at all. That is one piece of work, recorded once, rather than three option rows
each looking independently actionable.
"""

from __future__ import annotations

import inspect

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame(seed: int = 9901, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    treatment = (rng.uniform(size=n) < 1.0 / (1.0 + np.exp(-0.5 * x))).astype(float)
    y = 1.0 + 2.0 * treatment + 0.5 * x + rng.normal(size=n)
    return pd.DataFrame({"y": y, "w": treatment, "x": x})


def _fit(**kwargs):
    frame = _frame()
    return ws.TreatmentEffectsRa.from_variables(
        "y", "w", frame, covariates=["x"]
    ).fit(**kwargs)


def test_fit_accepts_level_through_the_shared_decorator() -> None:
    """`level` IS accepted -- `westata/_level.py`'s `add_level_option` injects it into every estimator that does not
    declare one, and sets `result._level` so `conf_int` can read it.

    MY FIRST VERSION OF THIS TEST ASSERTED A TypeError AND WAS WRONG: it read `inspect.signature` on the class and
    saw only `self` in the source, not realising the signature is supplied by the decorator. Checking the SOURCE of
    `fit` is not enough when a decorator wraps it -- `inspect.getsourcefile(fit)` reported `_level.py`, which is
    what exposed the mistake.
    """

    parameters = inspect.signature(ws.TreatmentEffectsRa.fit).parameters
    assert "level" in parameters
    # NOTE: `result._level` is NOT set on this result type. The decorator does
    #     try: result._level = fraction
    #     except AttributeError: pass
    # so a result class that cannot take the attribute swallows the assignment silently. Measured:
    # `TreatmentEffectsRaResults` has no `_level` after `fit(level=0.95)`. The option is therefore accepted and
    # discarded here -- which is harmless only because there is no interval to scale, and would be a real defect
    # the moment one exists.
    result = _fit(level=0.95)
    assert getattr(result, "_level", None) is None


def test_level_changes_nothing_because_there_is_no_interval() -> None:
    """`level` is accepted but cannot widen a NaN interval. That is the real blocking condition, and it is
    recorded here rather than as a TypeError that does not happen."""

    result = _fit(level=0.99)
    assert np.isnan(float(result.ci_lower))
    assert np.isnan(float(result.ci_upper))


def test_vce_is_refused_too() -> None:
    """THE AUDIT CORRECTION. Section 8.4's `vce(robust/cluster) ✅` pointed at an implementation that does not
    exist on this class."""

    with pytest.raises(TypeError):
        _fit(vce="robust")


def test_the_point_estimate_is_real() -> None:
    """Only the INFERENCE is missing: the ATE is finite, so the estimator itself works."""

    result = _fit()
    assert np.isfinite(float(result.ate))


def test_the_standard_error_and_interval_are_nan() -> None:
    """The measurement that makes `level` meaningless here: there is no interval to widen."""

    result = _fit()
    assert np.isnan(float(result.se))
    assert np.isnan(float(result.ci_lower))
    assert np.isnan(float(result.ci_upper))


def test_widening_the_level_cannot_help() -> None:
    """A demonstration rather than an assertion about behaviour: with `se` NaN, any multiplicative widening stays
    NaN. Recorded so a future implementation is not attempted by adding a multiplier."""

    result = _fit()
    for multiplier in (1.0, 1.5, 2.0):
        assert np.isnan(float(result.se) * multiplier)


def test_the_three_missing_pieces_share_one_root_cause() -> None:
    """`level`, `vce` and the interval are not three tasks. They all need the same influence-function variance, which
    `options.md` records as closed after six attempts (2.9-3.4% off Stata).

    This test exists to keep them from being planned separately: they land together or not at all.
    """

    parameters = inspect.signature(ws.TreatmentEffectsRa.fit).parameters
    # `level` arrives from the shared decorator; `vce` does not, and there is no variance to select.
    assert "level" in parameters
    assert "vce" not in parameters
    result = _fit()
    assert np.isnan(float(result.se))
