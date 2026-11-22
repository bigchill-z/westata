"""``xtpcse ..., rhotype()`` and ``np1``: how each panel's AR(1) coefficient is computed.

``xtpcse.sthlp:152-157`` lists four methods for the per-panel autocorrelation. Stata calls this "a
rarely used option" because all four are consistent and asymptotically equivalent -- but each is a
DIFFERENT finite-sample expression, and they give visibly different standard errors.

Only ``correlation(ar1)``/``psar1`` use rho at all, so these options are inert otherwise.

= ==========  =========================================================
   ``regress`` ``sum(e_t e_{t-1}) / sum(e_{t-1}^2)``   the default
   ``freg``    ``sum(e_t e_{t-1}) / sum(e_t^2)``       regression using leads
   ``tscorr``  ``sum(e_t e_{t-1}) / sum(e^2)``         whole-panel denominator
   ``dw``      ``1 - DW/2``, ``DW = sum((e_t - e_{t-1})^2) / sum(e^2)``
= ==========  =========================================================

MEASURED on StataNow 19.5 (25 panels x 10 periods), standard errors in (x1, x2, _cons) order::

    rhotype(regress)  0.06647071, 0.06773394, 0.04901664   (the default)
    rhotype(freg)     0.06653291, 0.06783457, 0.04875457
    rhotype(tscorr)   0.06662856, 0.06798156, 0.04837546
    rhotype(dw)       0.06582505, 0.06639217, 0.05283369

All four match Stata to every printed digit.

A subtlety that cost a measurement: ``tscorr`` and ``dw`` divide by the WHOLE panel's sum of squares,
so accumulating it over the before/after lag vectors double-counts every interior period (it appears
once as an "after" and once as a "before"). That pushed tscorr and dw off by ~1.6e-4 and 1.2e-3 while
regress and freg -- which use single-vector denominators -- were already exact.

``np1`` (``xtpcse.sthlp:164-168``) weights the panel coefficients by ``T_i`` instead of ``T_i - 1``
when pooling into a common rho, and applies only to UNBALANCED panels with ``correlation(ar1)``.
MEASURED on a balanced panel: it changes neither rho nor any standard error, exactly as documented.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError

#: StataNow 19.5, order (x1, x2, _cons).
STATA_SE = {
    "regress": (0.06647071, 0.06773394, 0.04901664),
    "freg": (0.06653291, 0.06783457, 0.04875457),
    "tscorr": (0.06662856, 0.06798156, 0.04837546),
    "dw": (0.06582505, 0.06639217, 0.05283369),
}


def _frame(seed: int = 5501) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    panels, periods = 25, 10
    entity = np.repeat(np.arange(panels), periods)
    time = np.tile(np.arange(1, periods + 1), panels)
    n = entity.size
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    y = (
        1.0
        + 0.6 * x1
        - 0.4 * x2
        + rng.normal(size=n)
        + np.repeat(rng.normal(0.0, 0.5, panels), periods)
    )
    return pd.DataFrame({"y": y, "x1": x1, "x2": x2, "cid": entity, "per": time})


def _fit(**kwargs):
    options = {"correlation": "ar1"}
    options.update(kwargs)
    return ws.PanelPcse.from_formula(
        "y ~ x1 + x2", _frame(), entity="cid", time="per", **options
    ).fit()


def _stata_order(result) -> list[float]:
    values = dict(
        zip(
            result.param_names,
            np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float))),
        )
    )
    return [values["x1"], values["x2"], values["Intercept"]]


@pytest.mark.parametrize("rhotype", ["regress", "freg", "tscorr", "dw"])
def test_every_rhotype_matches_stata(rhotype: str) -> None:
    assert _stata_order(_fit(rhotype=rhotype)) == pytest.approx(
        STATA_SE[rhotype], rel=1e-6
    )


def test_regress_is_the_default() -> None:
    assert _stata_order(_fit()) == pytest.approx(STATA_SE["regress"], rel=1e-6)


def test_the_four_methods_are_actually_different() -> None:
    """A guard: if `rhotype` were parsed and dropped all four would coincide."""

    values = {name: _stata_order(_fit(rhotype=name)) for name in STATA_SE}
    for left in values:
        for right in values:
            if left >= right:
                continue
            assert max(abs(a - b) for a, b in zip(values[left], values[right])) > 1e-4


def test_tscorr_and_dw_divide_by_the_whole_panel() -> None:
    """The mechanism behind the two methods that broke first.

    Both use the FULL panel sum of squares. Accumulating it over the lag vectors double-counts every
    interior period, which is a mistake that leaves `regress`/`freg` untouched -- so this test would
    still pass if only those two were checked.
    """

    tscorr = _stata_order(_fit(rhotype="tscorr"))
    dw = _stata_order(_fit(rhotype="dw"))
    regress = _stata_order(_fit(rhotype="regress"))
    for values in (tscorr, dw):
        assert max(abs(a - b) for a, b in zip(values, regress)) > 1e-4


@pytest.mark.parametrize("bad", ["ols", "ml", "nonsense"])
def test_an_unknown_rhotype_is_refused_by_name(bad: str) -> None:
    with pytest.raises(UnsupportedError, match="rhotype"):
        ws.PanelPcse.from_formula(
            "y ~ x1 + x2", _frame(), entity="cid", time="per", rhotype=bad
        )


def test_np1_is_a_no_op_on_a_balanced_panel() -> None:
    """`xtpcse.sthlp:164-168` says the two pooling weights only differ when panels are UNBALANCED.

    This fixture is balanced (25 x 10), so np1 must leave rho and every standard error unchanged --
    which is also what Stata does.
    """

    plain = _stata_order(_fit())
    with_np1 = _stata_order(_fit(np1=True))
    np.testing.assert_allclose(with_np1, plain, rtol=1e-12)
    assert with_np1 == pytest.approx(STATA_SE["regress"], rel=1e-6)
