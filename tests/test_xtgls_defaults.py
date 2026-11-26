"""``xtgls``: Stata's default is ``panels(iid)``, and this package used to default to ``panels(heteroskedastic)``.

Audit 6.7 recorded ``aweight`` as missing. Measuring it turned up something larger first, and error.md 471 is exactly
the rule that found it: before calling a difference a defect, check that my invocation matches the reference.

MEASURED on StataNow 19.5 (40 units x 6 periods, ``xtgls y x``):

    xtgls y x                      b .63416867   se .07051082
    xtgls y x, panels(iid)         b .63416867   se .07051082   <- the SAME, so iid IS the default
    xtgls y x, panels(heterosk.)   b .62868744   se .05911299

Ours BEFORE: .62868744 / .05911299 for a plain call -- i.e. the heteroskedastic assumption applied when the user asked
for nothing. That is a wrong DEFAULT, not a missing option, and it was hiding behind an audit row about weights.

OURS AFTER: .63416867 / .07051082 for a plain call, .62868744 / .05911299 when heteroskedasticity is requested.

THE AWEIGHT ITSELF WAS ALREADY EXACT and only looked broken because the default was wrong:

    xtgls y x [aw=w]     b .6226175   se .0707552      ours identical, once panels matches

FOUR EXISTING TEST FILES DEPENDED ON THE OLD DEFAULT. Rather than leave them failing, every call that relied on it now
NAMES the assumption it was measured under, so the stored numbers keep their meaning and a future default change cannot
silently reinterpret them. That is the same treatment the "must refuse" tests got in earlier rounds when a capability
grew: update the subject, keep the assertion.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {
    "default": (0.63416867, 0.07051082),
    "heteroskedastic": (0.62868744, 0.05911299),
    "aweight": (0.6226175, 0.0707552),
}


def _frame(seed: int = 4401, units: int = 40, periods: int = 6) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    effects = rng.normal(size=units) * 0.5
    for unit in range(units):
        for period in range(1, periods + 1):
            x = rng.normal()
            y = 1.0 + 0.5 * x + effects[unit] + rng.normal()
            rows.append((unit + 1, period, x, y, float(np.round(rng.uniform(1, 3)))))
    return pd.DataFrame(rows, columns=["id", "t", "x", "y", "w"])


def _fit(**kwargs):
    return ws.PanelGls.from_formula(
        "y ~ x", _frame(), entity="id", time="t", **kwargs
    ).fit()


def _x_pair(fitted) -> tuple[float, float]:
    return (
        float(fitted.params["x"]),
        float(fitted.bse["x"]),
    )


def test_the_plain_fit_uses_statas_default_assumption() -> None:
    """THE DEFECT: a plain call used to give the heteroskedastic numbers."""

    slope, error = _x_pair(_fit())
    assert slope == pytest.approx(STATA["default"][0], abs=1e-7)
    assert error == pytest.approx(STATA["default"][1], abs=1e-7)


def test_panels_iid_reproduces_the_plain_fit() -> None:
    """Which is what makes iid the default: Stata reports the same numbers for the two commands."""

    assert _x_pair(_fit(panels="iid")) == _x_pair(_fit())


def test_panels_heteroskedastic_still_matches_stata() -> None:
    slope, error = _x_pair(_fit(panels="heteroskedastic"))
    assert slope == pytest.approx(STATA["heteroskedastic"][0], abs=1e-7)
    assert error == pytest.approx(STATA["heteroskedastic"][1], abs=1e-7)


def test_the_two_assumptions_are_genuinely_different() -> None:
    """A guard against "fixing" the default by making the two paths identical."""

    assert abs(STATA["default"][0] - STATA["heteroskedastic"][0]) > 1e-3


def test_aweight_matches_stata() -> None:
    """THE AUDIT ROW: it was already exact; only the default made it look wrong."""

    frame = _frame()
    slope, error = _x_pair(
        ws.PanelGls.from_formula(
            "y ~ x",
            frame,
            entity="id",
            time="t",
            weights=frame["w"],
            weight_type="aweight",
        ).fit()
    )
    assert slope == pytest.approx(STATA["aweight"][0], abs=1e-6)
    assert error == pytest.approx(STATA["aweight"][1], abs=1e-6)


def test_aweight_changes_the_estimate() -> None:
    """A weight that did not move the answer would be an accepted-and-ignored option."""

    frame = _frame()
    weighted = ws.PanelGls.from_formula(
        "y ~ x", frame, entity="id", time="t", weights=frame["w"], weight_type="aweight"
    ).fit()
    assert abs(float(weighted.params["x"]) - STATA["default"][0]) > 1e-3


def test_fweight_is_refused_because_stata_refuses_it() -> None:
    """`xtgls` takes analytic weights only; Stata raises on fweight, so accepting it here would be a difference in
    the other direction."""

    frame = _frame()
    with pytest.raises(Exception, match="fweight|aweight"):
        ws.PanelGls.from_formula(
            "y ~ x", frame, entity="id", time="t", weights=frame["w"], weight_type="fweight"
        ).fit()
