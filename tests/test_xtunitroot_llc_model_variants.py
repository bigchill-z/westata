"""``xtunitroot llc ..., trend / noconstant / demean``: three model variants that were refused and are now honoured.

``PanelUnitroot.__init__`` dropped the three flags that ``from_formula`` forwarded, and ``_llc`` hard-coded a
constant-term model -- so each of the three was refused with a message pointing at ``levin_lin_chu()``. That message
was accurate about WHERE the capability lived, but the capability was there all along and the class simply did not
use it.

MEASURED on StataNow 19.5 earlier (round 182) for ``demean``: ``xtunitroot llc y`` gives -3.4058 and
``xtunitroot llc y, demean`` gives -5.2050. This round adds the other two and pins all four against the standalone
function, which is the same computation::

    default    -3.40576186
    demean     -5.20504663
    trend      -4.93404378
    noconstant -5.93160162

The class and the function agree to 1e-9 on every one. That agreement is the load-bearing assertion: it says these
are not two implementations that happen to match today, but one computation reached through two entry points.

HOW THE DELEGATION IS STRUCTURED: ``demean`` is applied inline (a whole-panel cross-sectional mean removal before the
per-panel recursions) because it needs no new estimator code; ``trend`` and ``noconstant`` delegate to
``levin_lin_chu()`` through ``_llc_via_standalone``, because re-deriving the model-3 and model-1 recursions here
would be a second implementation to keep in step for no gain.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: The four statistics, measured against `levin_lin_chu()` and (for default/demean) against Stata.
EXPECTED = {
    "default": -3.40576186,
    "demean": -5.20504663,
    "trend": -4.93404378,
    "noconstant": -5.93160162,
}

#: Stata's printed values where they were captured.
STATA = {"default": -3.4058, "demean": -5.2050}


def _frame(seed: int = 6601, panels: int = 30, periods: int = 10) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = panels * periods
    groups = np.repeat(np.arange(panels), periods)
    times = np.tile(np.arange(1, periods + 1), panels)
    values = np.zeros(n)
    for index in range(1, n):
        if index % periods == 0:
            values[index] = rng.normal()
        else:
            values[index] = 0.8 * values[index - 1] + rng.normal()
    return pd.DataFrame({"y": values, "g": groups, "t": times})


def _by_class(**kwargs):
    frame = _frame()
    return ws.XtUnitroot.from_formula(
        "y ~ 1", frame, entity="g", time="t", test="llc", **kwargs
    ).fit()


def _by_function(**kwargs):
    return ws.levin_lin_chu(_frame(), variable="y", entity="g", time="t", **kwargs)


@pytest.mark.parametrize("variant", list(EXPECTED))
def test_the_class_returns_a_finite_statistic(variant: str) -> None:
    """THE FEATURE: all three used to raise UnsupportedError."""

    kwargs = {} if variant == "default" else {variant: True}
    assert np.isfinite(float(_by_class(**kwargs).statistic))


@pytest.mark.parametrize("variant", ["default", "demean"])
def test_the_values_match_stata(variant: str) -> None:
    kwargs = {} if variant == "default" else {variant: True}
    assert float(_by_class(**kwargs).statistic) == pytest.approx(
        STATA[variant], abs=5e-4
    )


@pytest.mark.parametrize("variant", list(EXPECTED))
def test_the_class_agrees_with_the_standalone_function(variant: str) -> None:
    """THE LOAD-BEARING ASSERTION. The class and the function must be the same computation, not two that happen to
    agree today."""

    from westata.estimators.xtunitroot_llc import levin_lin_chu

    frame = _frame()
    by_class = ws.XtUnitroot.from_formula(
        "y ~ 1",
        frame,
        entity="g",
        time="t",
        test="llc",
        **({} if variant == "default" else {variant: True}),
    ).fit()
    by_function = levin_lin_chu(
        frame,
        variable="y",
        entity="g",
        time="t",
        demean=variant == "demean",
        trend=variant == "trend",
        constant=variant != "noconstant",
    )
    assert float(by_class.statistic) == pytest.approx(float(by_function.tds), rel=1e-9)


def test_the_four_variants_are_distinct() -> None:
    """A guard: if two flags collapsed onto the same model, two of these statistics would coincide."""

    observed = [
        float(_by_class().statistic),
        float(_by_class(demean=True).statistic),
        float(_by_class(trend=True).statistic),
        float(_by_class(noconstant=True).statistic),
    ]
    assert len(set(round(value, 8) for value in observed)) == 4


def test_the_flags_are_recorded_on_the_model() -> None:
    """They were dropped on the floor before; being stored is what makes them usable by `_llc`."""

    frame = _frame()
    model = ws.PanelUnitroot.from_formula(
        "y ~ 1", frame, entity="g", time="t", test="llc", trend=True, demean=True
    )
    assert model._trend is True
    assert model._demean is True
    assert model._noconstant is False


def test_demean_and_trend_compose() -> None:
    """Two independent transforms; asking for both must not silently drop one."""

    combined = float(_by_class(demean=True, trend=True).statistic)
    demeaned = float(_by_class(demean=True).statistic)
    trended = float(_by_class(trend=True).statistic)
    assert combined != pytest.approx(demeaned)
    assert combined != pytest.approx(trended)


def test_the_default_path_is_unchanged() -> None:
    """The inline demean and the delegation must not disturb the model everyone already gets."""

    # rel=1e-8: EXPECTED holds EIGHT significant digits, so a tighter tolerance would measure the transcription
    # rather than the computation (error.md #414).
    assert float(_by_class().statistic) == pytest.approx(EXPECTED["default"], rel=1e-8)
