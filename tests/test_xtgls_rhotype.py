"""``xtgls ..., rhotype()``: the AR(1) formula changes the estimates, and the default is `regress`.

``xtgls.sthlp:167-175`` names ``dw``, ``nagar``, ``theil`` and ``tscorr``; ``xtpcse.sthlp:152-157`` names
``regress``, ``freg``, ``tscorr`` and ``dw``. The two commands overlap without being equal, and MEASURED on
StataNow 19.5 the absent option reports ``e(rhotype) = "regress"``.

Targets (20 panels x 8 periods, ``panels(heteroskedastic) corr(ar1)``, coefficient on ``x``)::

    (default)    0.6368591984
    rhotype(dw)  0.6328044058
    rhotype(tscorr) 0.6396790981

All three match to every digit, and they DIFFER -- so the option genuinely reaches the estimator rather
than being stored and ignored.

``nagar`` AND ``theil`` ARE REFUSED. No closed form here reproduces Stata's nagar value (0.5340429193982625
on this fixture): the natural bias-corrected variants give 0.2626 and 0.3035, while the plain ones give
0.4209 (`regress`) and 0.5101 (`dw`). Reporting a formula 0.23 away under the name "nagar" would be worse
than refusing, so construction raises with the supported set named.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError

#: StataNow 19.5, coefficient on `x`.
STATA = {
    "regress": 0.6368591984,
    "dw": 0.6328044058,
    "tscorr": 0.6396790981,
}


def _frame(seed: int = 8811) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    panels, periods = 20, 8
    entity = np.repeat(np.arange(panels), periods)
    time = np.tile(np.arange(1, periods + 1), panels)
    x = rng.normal(size=entity.size)
    effect = np.repeat(rng.normal(size=panels), periods) * 0.5
    y = 1.0 + 0.6 * x + effect + rng.normal(size=entity.size) * 0.5
    return pd.DataFrame({"y": y, "x": x, "e": entity, "t": time})


def _coefficient(rhotype: str | None = None) -> float:
    kwargs = {} if rhotype is None else {"rhotype": rhotype}
    result = ws.PanelGls.from_formula(
        "y ~ x",
        _frame(),
        entity="e",
        time="t",
        panels="heteroskedastic",
        corr="ar1",
        **kwargs,
    ).fit()
    names = [str(n) for n in result.param_names]
    return float(np.asarray(result.params, dtype=float)[names.index("x")])


@pytest.mark.parametrize("rhotype", ["regress", "dw", "tscorr"])
def test_each_rhotype_matches_stata(rhotype: str) -> None:
    assert _coefficient(rhotype) == pytest.approx(STATA[rhotype], rel=1e-9)


def test_the_default_is_regress() -> None:
    """The absent option must equal an explicit `regress`, and Stata reports that label."""

    assert _coefficient() == pytest.approx(_coefficient("regress"), rel=1e-14)
    assert _coefficient() == pytest.approx(STATA["regress"], rel=1e-9)


def test_the_choices_give_different_estimates() -> None:
    """THE ASSERTION THAT PROVES THE WIRING. An earlier attempt added the parameter to `from_formula`
    without passing it to the constructor, so all three returned the `regress` answer."""

    values = {name: _coefficient(name) for name in STATA}
    assert abs(values["dw"] - values["regress"]) > 1e-4
    assert abs(values["tscorr"] - values["regress"]) > 1e-4
    assert abs(values["tscorr"] - values["dw"]) > 1e-4


@pytest.mark.parametrize("rhotype", ["nagar", "theil"])
def test_unimplemented_rhotypes_are_refused(rhotype: str) -> None:
    """Stata accepts both; this implementation does not reproduce them, and says so instead of
    silently substituting the default (which would misreport an estimate by ~0.23 in rho)."""

    with pytest.raises(UnsupportedError, match="rhotype"):
        ws.PanelGls.from_formula(
            "y ~ x", _frame(), entity="e", time="t", corr="ar1", rhotype=rhotype
        )


def test_an_unknown_rhotype_is_refused() -> None:
    with pytest.raises(UnsupportedError, match="rhotype"):
        ws.PanelGls.from_formula(
            "y ~ x", _frame(), entity="e", time="t", corr="ar1", rhotype="cosine"
        )


def test_rhotype_is_ignored_when_corr_is_not_ar1() -> None:
    """Without `corr(ar1)` there is no AR(1) coefficient to compute, so the option must not raise on a
    name it would never use."""

    result = ws.PanelGls.from_formula(
        "y ~ x",
        _frame(),
        entity="e",
        time="t",
        panels="heteroskedastic",
        corr="independent",
        rhotype="dw",
    ).fit()
    assert np.isfinite(float(np.asarray(result.params, dtype=float)[1]))
