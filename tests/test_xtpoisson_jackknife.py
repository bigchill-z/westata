"""``xtpoisson ..., vce(jackknife)``: exact. ``vce(bootstrap)``: refused, with the measurement.

Audit 6.4 recorded both as missing. One is now implemented and pinned; the other is refused rather than returned with
a wrong number.

MEASURED on StataNow 19.5 (40 x 8 panel, ``xtpoisson cnt x, re``):

    model-based        b .5590144   se .0458394
    vce(jackknife)     b .5590144   se .0535116
    vce(bootstrap)     b .5590144   se .0431771

OURS: .0458391, .0535115, and .5955966 for the bootstrap -- the jackknife agrees to 1e-7 and the bootstrap is 14x too
large.

WHY THE JACKKNIFE RESAMPLES PANELS, NOT ROWS. ``xtpoisson.sthlp`` states that ``vce(robust)`` is equivalent to
``vce(cluster panelvar)``; the panel is the resampling unit for this command, and dropping single rows from a 40-panel
fit would give a variance of the wrong order.

WHY THE BOOTSTRAP IS REFUSED. A bootstrap sample DUPLICATES panels, and the refitted model then sees a group
structure that does not reproduce Stata's. Re-compacting the group labels with ``pd.factorize`` -- the obvious fix for
"duplicated panels look like extra groups" -- did NOT change the number (.5955966 either way), so the cause is
somewhere else and has not been found. Returning .5955966 would be the "accepted but ignored" defect this project
keeps finding; the refusal names the jackknife, which works.

A TEST-ORDERING NOTE: the assertion that the jackknife point estimate does not move is what shows the option is a
variance estimator rather than a different fit, and it is the one that would catch a resampling loop that accidentally
changed the parameters.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"coef": 0.5590144, "se_model": 0.0458394, "se_jackknife": 0.0535116}


def _frame(seed: int = 4401, units: int = 40, periods: int = 8) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    effects = rng.normal(size=units) * 0.4
    for unit in range(units):
        for period in range(1, periods + 1):
            x = rng.normal()
            mean = np.exp(0.3 + 0.5 * x + effects[unit])
            rows.append((unit + 1, period, x, float(rng.poisson(mean))))
    return pd.DataFrame(rows, columns=["id", "t", "x", "cnt"])


def _fit(**kwargs):
    return ws.PanelPoisson.from_formula(
        "cnt ~ x", _frame(), entity="id", time="t"
    ).fit(**kwargs)


def _by_name(fitted, attr: str) -> float:
    names = [str(name) for name in fitted.param_names]
    return float(np.asarray(getattr(fitted, attr), dtype=float)[names.index("x")])


def test_the_model_based_fit_matches_stata() -> None:
    """The fixture guard: the jackknife comparison means nothing if the baseline is off."""

    assert _by_name(_fit(), "params") == pytest.approx(STATA["coef"], abs=1e-6)
    assert _by_name(_fit(), "bse") == pytest.approx(STATA["se_model"], abs=1e-5)


def test_jackknife_is_accepted() -> None:
    """THE FEATURE: cov_type='jackknife' raised UnsupportedError before this round."""

    assert _fit(cov_type="jackknife") is not None


def test_the_jackknife_standard_error_matches_stata() -> None:
    """.0535115 against Stata's .0535116."""

    assert _by_name(_fit(cov_type="jackknife"), "bse") == pytest.approx(
        STATA["se_jackknife"], abs=1e-6
    )


def test_the_jackknife_point_estimate_does_not_move() -> None:
    """A resampling VCE estimates a variance; a changed coefficient would mean the option leaked into the fit."""

    assert _by_name(_fit(cov_type="jackknife"), "params") == pytest.approx(
        STATA["coef"], abs=1e-6
    )


def test_the_jackknife_error_differs_from_the_model_based_one() -> None:
    """A guard against a silent no-op: resampling has to change something."""

    assert abs(
        _by_name(_fit(cov_type="jackknife"), "bse") - STATA["se_model"]
    ) > 1e-4


def test_bootstrap_is_refused() -> None:
    """THE HONEST REFUSAL. Stata gives .0431771; this implementation produces .5955966, 14x too large, and
    re-compacting the duplicated panel labels did not change it. Returning that number would be worse than
    saying the option is not ready."""

    with pytest.raises(Exception, match="bootstrap"):
        _fit(cov_type="bootstrap")


def test_the_bootstrap_refusal_names_the_working_alternative() -> None:
    """A caller who asked for a resampling VCE should learn that one of them works."""

    with pytest.raises(Exception) as captured:
        _fit(cov_type="bootstrap")
    assert "jackknife" in str(captured.value)
