"""``xtgls ..., force``: the time-dependent structures refuse unequally spaced data unless forced.

``xtgls.sthlp:190-198``: the time-dependent correlation structures "require that observations be equally
spaced so that calculations based on lags correspond to a constant time change. If you specify a time
variable indicating that observations are not equally spaced, the (time dependent) model will not be fit.
If you also specify ``force``, the model will be fit, and it will be assumed that the lags based on the
data ordered by the time variable are appropriate."

MEASURED on StataNow 19.5 (15 panels, periods 1/2/4/7/11)::

    xtgls y x, panels(hetero) corr(ar1)          r(459) "t is not regularly spaced or does not have interval 1"
    xtgls y x, panels(hetero) corr(ar1) force    b 0.44773585
    xtgls y x, panels(hetero) corr(independent)  b 0.44399076    (the check does not apply)

WHAT THIS FIXED: before it, the package fitted the AR(1) structure on unequally spaced data WITHOUT
complaint, and its answer (0.44773585) was exactly Stata's `force` result. So the estimator was right and
the guard was missing -- the library was permanently in "force" mode while presenting itself as the
default.

The step is compared WITHIN each panel, so a panel that starts later is still regular; only a gap INSIDE a
panel makes the lag structure inapplicable.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError

#: StataNow 19.5.
STATA_FORCED = 0.44773585
STATA_INDEPENDENT = 0.44399076
#: Balanced 20x8 panel, corr(ar1) without force.
STATA_REGULAR = 0.6368591984


def _unequal_frame(seed: int = 9911) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    panels = 15
    rows = []
    for panel in range(panels):
        for period in (1, 2, 4, 7, 11):
            rows.append((panel, period))
    frame = pd.DataFrame(rows, columns=["e", "t"])
    frame["x"] = rng.normal(size=len(frame))
    effect = {panel: rng.normal() * 0.5 for panel in range(panels)}
    frame["y"] = [
        1.0 + 0.6 * x + effect[panel] + rng.normal() * 0.5
        for x, panel in zip(frame["x"], frame["e"])
    ]
    return frame


def _equal_frame(seed: int = 8811) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    panels, periods = 20, 8
    entity = np.repeat(np.arange(panels), periods)
    time = np.tile(np.arange(1, periods + 1), panels)
    x = rng.normal(size=entity.size)
    effect = np.repeat(rng.normal(size=panels), periods) * 0.5
    y = 1.0 + 0.6 * x + effect + rng.normal(size=entity.size) * 0.5
    return pd.DataFrame({"y": y, "x": x, "e": entity, "t": time})


def _coefficient(frame: pd.DataFrame, **kwargs) -> float:
    result = ws.PanelGls.from_formula(
        "y ~ x", frame, entity="e", time="t", panels="heteroskedastic", **kwargs
    ).fit()
    names = [str(n) for n in result.param_names]
    return float(np.asarray(result.params, dtype=float)[names.index("x")])


def test_ar1_refuses_unequal_spacing_without_force() -> None:
    """THE REGRESSION: this used to fit silently."""

    with pytest.raises(ConsistencyError, match="regularly spaced"):
        _coefficient(_unequal_frame(), corr="ar1")


def test_force_fits_and_matches_stata() -> None:
    assert _coefficient(_unequal_frame(), corr="ar1", force=True) == pytest.approx(
        STATA_FORCED, rel=1e-8
    )


def test_the_check_does_not_apply_to_corr_independent() -> None:
    """``corr(independent)`` has no lag structure, so uneven spacing is irrelevant to it."""

    assert _coefficient(
        _unequal_frame(), corr="independent"
    ) == pytest.approx(STATA_INDEPENDENT, rel=1e-8)


def test_regular_data_needs_no_force() -> None:
    """The guard must not fire on the ordinary case."""

    assert _coefficient(_equal_frame(), corr="ar1") == pytest.approx(
        STATA_REGULAR, rel=1e-9
    )


def test_force_changes_nothing_on_regular_data() -> None:
    """`force` overrides a check; it must not alter the estimator when there is nothing to override."""

    assert _coefficient(_equal_frame(), corr="ar1", force=True) == pytest.approx(
        _coefficient(_equal_frame(), corr="ar1"), rel=1e-14
    )


def test_a_late_starting_panel_is_still_regular() -> None:
    """The step is compared WITHIN a panel, so a panel that begins at period 5 is fine as long as its
    own spacing is constant. Testing this keeps the check from being written as a global-difference test,
    which would reject such a panel."""

    rng = np.random.default_rng(4242)
    rows = []
    for panel in range(12):
        start = 1 if panel % 2 == 0 else 5
        for step in range(6):
            rows.append((panel, start + step))
    frame = pd.DataFrame(rows, columns=["e", "t"])
    frame["x"] = rng.normal(size=len(frame))
    effect = {panel: rng.normal() * 0.5 for panel in range(12)}
    frame["y"] = [
        1.0 + 0.6 * x + effect[panel] + rng.normal() * 0.5
        for x, panel in zip(frame["x"], frame["e"])
    ]
    # Must NOT raise.
    value = _coefficient(frame, corr="ar1")
    assert np.isfinite(value)
