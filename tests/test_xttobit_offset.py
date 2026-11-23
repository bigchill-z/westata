"""``xttobit ..., offset()``: the shift reaches the random-effects latent index.

MEASURED on StataNow 19.5 (25 panels x 6 periods, censored below at -0.5)::

    xttobit y x, ll(-0.5)              b 0.79394855  1.06964435  0.56744576  0.50597865
    xttobit y x, ll(-0.5) offset(off)  b 0.78764302  1.05514418  0.54097537  0.58805847

so the option moves both the slope and the intercept materially.

WHY THIS CLASS NEEDS THE SHIFT IN FOUR PLACES: `PanelTobit` forms a linear predictor in the conditional
likelihood used by the random-effects integration, in the starting values, in the fitted values it reports,
and in the pooled comparison log-likelihood. A shift present in some of them and absent from others
returns a fit that looks entirely reasonable and is wrong -- the same failure mode recorded for `xtnbreg`
in round 121, which is why the shift is applied at each site rather than once.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError

#: StataNow 19.5, parameter order (_cons, x, sigma_u, sigma_e).
STATA_BASE = {
    "_cons": 1.06964435,
    "x": 0.79394855,
    "sigma_u": 0.56744576,
    "sigma_e": 0.50597865,
}
STATA_OFFSET = {
    "_cons": 1.05514418,
    "x": 0.78764302,
    "sigma_u": 0.54097537,
    "sigma_e": 0.58805847,
}


def _frame(seed: int = 6611) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    panels, periods = 25, 6
    entity = np.repeat(np.arange(panels), periods)
    time = np.tile(np.arange(1, periods + 1), panels)
    x = rng.normal(size=entity.size)
    effect = np.repeat(rng.normal(size=panels), periods) * 0.6
    latent = 1.0 + 0.8 * x + effect + rng.normal(size=entity.size) * 0.5
    y = np.clip(latent, -0.5, None)
    shift = rng.normal(size=entity.size) * 0.3
    return pd.DataFrame({"y": y, "x": x, "off": shift, "e": entity, "t": time})


def _by_name(**kwargs) -> dict[str, float]:
    result = ws.PanelTobit.from_formula(
        "y ~ x", _frame(), entity="e", time="t", lower=-0.5, **kwargs
    ).fit()
    return dict(
        zip((str(n) for n in result.param_names), np.asarray(result.params, dtype=float))
    )


def test_the_plain_fit_matches_stata() -> None:
    by_name = _by_name()
    for name, expected in STATA_BASE.items():
        assert by_name[name] == pytest.approx(expected, rel=1e-6)


def test_the_offset_fit_matches_stata() -> None:
    by_name = _by_name(offset="off")
    for name, expected in STATA_OFFSET.items():
        assert by_name[name] == pytest.approx(expected, rel=1e-6)


def test_the_offset_actually_changes_the_fit() -> None:
    """A guard: if `offset` were parsed and dropped the two fits would coincide."""

    plain = _by_name()
    shifted = _by_name(offset="off")
    assert abs(shifted["x"] - plain["x"]) > 1e-3
    assert abs(shifted["_cons"] - plain["_cons"]) > 1e-3


def test_the_offset_shift_is_recorded_on_the_model() -> None:
    model = ws.PanelTobit.from_formula(
        "y ~ x", _frame(), entity="e", time="t", lower=-0.5, offset="off"
    )
    assert getattr(model, "_panel_offset", None) is not None
    np.testing.assert_allclose(
        np.asarray(model._panel_offset, dtype=float),
        _frame()["off"].to_numpy(),
        rtol=1e-12,
    )


def test_an_offset_naming_a_missing_column_is_refused() -> None:
    with pytest.raises(ConsistencyError, match="not in the data"):
        ws.PanelTobit.from_formula(
            "y ~ x", _frame(), entity="e", time="t", lower=-0.5, offset="nonexistent"
        )


def test_the_censoring_point_still_binds() -> None:
    """The offset shifts the index, not the censoring threshold, so the censored count must not move."""

    plain = ws.PanelTobit.from_formula(
        "y ~ x", _frame(), entity="e", time="t", lower=-0.5
    ).fit()
    shifted = ws.PanelTobit.from_formula(
        "y ~ x", _frame(), entity="e", time="t", lower=-0.5, offset="off"
    ).fit()
    assert float(plain.e["N"]) == float(shifted.e["N"])
