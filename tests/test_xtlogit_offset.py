"""``xtlogit ..., offset()``: accepted by ``from_formula`` and then ignored by the likelihood.

Audit 6.2 recorded ``offset()``/``constraints()`` as missing on ``PanelLogit``. Checking the signatures showed
``PanelLogit.from_formula`` did not accept ``offset`` at all -- and implementing it exposed a SECOND defect: adding
the parameter is not enough, because the shared random-effects likelihood never read the shift either.

MEASURED on StataNow 19.5 (40 x 8 panel, a known per-row offset entering the true linear predictor):

    xtlogit y x, re              b .72067119   se .14121655
    xtlogit y x, re offset(off)  b .70680135   se .14467244

Ours reproduces both: .7206712 / .1412169 and .7068012 / .1446727.

THE TWO-STEP FAILURE IS THE POINT. After adding ``offset=`` to ``from_formula`` and wiring the shared
``_resolve_panel_offset`` resolver, the option was ACCEPTED and the estimate was UNCHANGED at .72067118 -- exactly the
"accepted and ignored" shape this project keeps finding. The shift had to be applied inside ``_fit_random``:

    _linear = X @ beta
    if _shift is not None:
        _linear = _linear + np.asarray(_shift, dtype=float)
    eta = _linear[rows][:, :, None]

A test that only checked "does fit(offset=...) raise?" would have passed on the broken version.

WHAT IS STILL OPEN: ``constraints()`` on PanelLogit. The machinery exists -- PanelProbit.fit carries a complete
inline implementation (null-space projection, particular solution, and the "zero the constrained rows and columns"
covariance treatment) -- but porting it is a separate change and was not attempted here rather than half-done.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {
    "plain": {"coef": 0.72067119, "se": 0.14121655},
    "offset": {"coef": 0.70680135, "se": 0.14467244},
}


def _frame(seed: int = 4401, units: int = 40, periods: int = 8) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    effects = rng.normal(size=units) * 0.5
    for unit in range(units):
        for period in range(1, periods + 1):
            x = rng.normal()
            shift = rng.normal() * 0.5
            probability = 1.0 / (1.0 + np.exp(-(0.3 + 0.7 * x + effects[unit] + shift)))
            rows.append(
                (unit + 1, period, x, shift, float(rng.random() < probability))
            )
    return pd.DataFrame(rows, columns=["id", "t", "x", "off", "y"])


def _fit(**kwargs):
    frame = _frame()
    return ws.PanelLogit.from_formula(
        "y ~ x", frame, entity="id", time="t", **kwargs
    ).fit()


def _x(fitted) -> tuple[float, float]:
    """Look the coefficients up BY NAME -- the panel results carry /lnsig2u too."""

    names = [str(name) for name in fitted.param_names]
    position = names.index("x")
    return (
        float(np.asarray(fitted.params, dtype=float)[position]),
        float(np.asarray(fitted.bse, dtype=float)[position]),
    )


def test_offset_is_accepted() -> None:
    """THE FIRST FIX: the parameter did not exist on `from_formula`."""

    assert _fit(offset="off") is not None


def test_the_plain_fit_matches_stata() -> None:
    coef, se = _x(_fit())
    assert coef == pytest.approx(STATA["plain"]["coef"], abs=1e-6)
    assert se == pytest.approx(STATA["plain"]["se"], abs=1e-6)


def test_the_offset_fit_matches_stata() -> None:
    coef, se = _x(_fit(offset="off"))
    assert coef == pytest.approx(STATA["offset"]["coef"], abs=1e-6)
    assert se == pytest.approx(STATA["offset"]["se"], abs=1e-6)


def test_the_offset_actually_changes_the_estimate() -> None:
    """THE SECOND FIX, and the assertion that would have caught the first attempt: the option was accepted with the
    estimate unchanged at .72067118, which looks like a working feature to a signature check and is not."""

    assert _x(_fit(offset="off"))[0] != pytest.approx(_x(_fit())[0], abs=1e-9)


def test_an_unknown_offset_column_is_refused() -> None:
    with pytest.raises(Exception, match="offset|not in the data"):
        _fit(offset="nope")


def test_omitting_the_offset_leaves_the_fit_untouched() -> None:
    assert _x(_fit(offset=None)) == pytest.approx(_x(_fit()), abs=0.0)
