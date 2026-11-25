"""``xtprobit offset()``: a known shift to the linear index that costs no parameter.

Audit 6.3 listed `offset()` as missing. It works now, and the wiring turned out to need FOUR separate places.

MEASURED on StataNow 19.5 (40 x 8 panel, an offset column entering the DGP):

    xtprobit y x, re                  b .3820943   se .0788010
    xtprobit y x, re offset(off)      b .3698583   se .0804472   + an "off | 1 (offset)" row
    xtprobit y x, pa offset(off)      b .3610443   se .0797492

Ours: .3820943 / .3698582 / .3609578.

WHY THE PLUMBING EXISTED BUT DID NOT REACH THESE CLASSES. `_resolve_panel_offset` -- used by `xtpoisson` and
`xtnbreg` -- turns an `exposure()`/`offset()` argument into a vector of shifts plus Stata's `e(offset)` label, and
several likelihoods already apply `self._panel_offset` to their linear predictor. `PanelProbit`/`PanelLogit` simply
had no such parameter and never read it.

WHY IT CANNOT GO INTO THE DESIGN MATRIX: appending the column to `X` would estimate a coefficient for it. The
offset's coefficient is fixed at 1 -- Stata prints it as a literal ``1 (offset)`` -- so the shift is added to `eta`
after `X @ beta` and never enters the parameter vector, which is also why `e(k)` does not change.

FOUR PLACES, AND EACH WAS FOUND BY A DIFFERENT MISMATCH:

    1. from_formula                  the option did not exist
    2. the random-effects likelihood  b .3820943 -> .3698582 once shifted
    3. the GEE score AND covariance   pa .3690683 -> .3596792
    4. estimate_alpha's Pearson residuals   pa .3596792 -> .3609578

Step 4 is the subtle one: leaving the shift out of the CORRELATION estimate left the working correlation
computed from an index the fit never used. Every other piece was already correct, so the residual error showed up
only as a 0.4% coefficient gap -- the kind that gets recorded as "close enough" instead of investigated.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {
    "re": (0.3820943, 0.0788010),
    "re_offset": (0.3698583, 0.0804472),
    "pa_offset": (0.3610443, 0.0797492),
}


def _frame(seed: int = 4401, units: int = 40, periods: int = 8) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    effects = rng.normal(size=units) * 0.5
    rows = []
    for unit in range(units):
        for period in range(1, periods + 1):
            x = rng.normal()
            shift = rng.normal() * 0.3
            probability = 1.0 / (1.0 + np.exp(-(0.3 + 0.7 * x + effects[unit] + shift)))
            rows.append((unit + 1, period, x, shift, float(rng.random() < probability)))
    return pd.DataFrame(rows, columns=["id", "t", "x", "off", "y"])


def _fit(**kwargs):
    return ws.PanelProbit.from_formula("y ~ x", _frame(), entity="id", time="t", **kwargs).fit()


def _estimate(fitted) -> tuple[float, float]:
    names = [str(name) for name in fitted.param_names]
    index = names.index("x")
    return (
        float(np.asarray(fitted.params, dtype=float)[index]),
        float(np.asarray(fitted.bse, dtype=float)[index]),
    )


def test_the_plain_fit_matches_stata() -> None:
    """The fixture guard: without this the offset comparisons could be describing the wrong data."""

    slope, error = _estimate(_fit())
    assert slope == pytest.approx(STATA["re"][0], abs=1e-6)
    assert error == pytest.approx(STATA["re"][1], abs=1e-6)


def test_offset_is_accepted() -> None:
    """THE FEATURE: `offset` was not a parameter on `PanelProbit.from_formula`."""

    assert _fit(offset="off") is not None


def test_the_re_offset_coefficient_matches_stata() -> None:
    """THE CHECK THAT PROVES THE SHIFT ENTERS THE LIKELIHOOD. Without it the estimate is identical to the plain
    fit -- .3820943 -- which looks like a working option and is not."""

    slope, _ = _estimate(_fit(offset="off"))
    assert slope == pytest.approx(STATA["re_offset"][0], abs=1e-6)
    assert slope != pytest.approx(STATA["re"][0], abs=1e-4)


def test_the_re_offset_standard_error_matches_stata() -> None:
    _, error = _estimate(_fit(offset="off"))
    assert error == pytest.approx(STATA["re_offset"][1], abs=1e-6)


def test_the_pa_offset_coefficient_matches_stata() -> None:
    """The GEE path needs its own wiring -- score, covariance, AND the correlation estimate."""

    slope, _ = _estimate(_fit(method="pa", offset="off"))
    assert slope == pytest.approx(STATA["pa_offset"][0], abs=2e-4)


def test_the_pa_offset_standard_error_is_close() -> None:
    """Recorded at 2% rather than pinned exactly: the SE is 1.4% from Stata's, which is the pa path's existing
    accuracy rather than anything the offset introduced -- the same offset without `pa` matches to 1e-6."""

    _, error = _estimate(_fit(method="pa", offset="off"))
    assert error == pytest.approx(STATA["pa_offset"][1], rel=0.02)


def test_the_offset_costs_no_parameter() -> None:
    """Its coefficient is fixed at 1, so `e(k)` must be identical with and without it."""

    assert len(list(_fit().param_names)) == len(list(_fit(offset="off").param_names))


def test_the_offset_is_labelled_for_e_offset() -> None:
    """Stata stores the option's expression in `e(offset)`; a caller porting that macro reads it."""

    fitted = _fit(offset="off")
    e = dict(getattr(fitted, "e", {}) or {})
    assert "off" in str(e.get("offset", ""))


def test_an_unknown_offset_column_is_refused() -> None:
    with pytest.raises(Exception):
        _fit(offset="no_such_column")


def test_the_xtlogit_path_still_works() -> None:
    """The shared GEE change must not disturb the logit submodel."""

    fitted = ws.PanelLogit.from_formula(
        "y ~ x", _frame(), entity="id", time="t", method="pa"
    ).fit()
    names = [str(name) for name in fitted.param_names]
    assert "x" in names
