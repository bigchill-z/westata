"""``xtpoisson exposure()/offset()``: accepted by Stata, and it shifts BOTH fit routes.

The audit listed ``exposure()/offset()`` as missing for ``xtpoisson``. Stata accepts both, on ``fe``
as well as ``re``. MEASURED on StataNow 19.5 (40 panels x 8 periods, exposure varying WITHIN a panel
over 0.5..2.0)::

    xtpoisson cnt x, fe                 b = 0.54432572
    xtpoisson cnt x, fe exposure(expo)  b = 0.58222264
    xtpoisson cnt x, re                 b = 0.52667666, 0.49000549, -3.61792599
    xtpoisson cnt x, re exposure(expo)  b = 0.53749628, 0.26188563, -6.13070223

WHY ``fe`` IS NOT IMMUNE: the conditional (multinomial) likelihood removes the panel effect by
differencing within a panel, but a TIME-VARYING exposure does not cancel under that difference -- it
is a known shift to each period's linear index, so it stays in the likelihood. Treating the offset as
if only the random-effects route needed it would have left ``fe`` silently unshifted.

``exposure(expo)`` and ``offset(log(expo))`` give the SAME coefficients and differ only in the macro,
exactly as in the non-panel family: ``e(offset) = "ln(expo)"`` for an exposure (the log is what enters
the predictor) and the bare name for an offset. With neither option the macro is ABSENT.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError

#: StataNow 19.5.
STATA_FE = 0.54432572
STATA_FE_EXPOSED = 0.58222264
STATA_RE = (0.52667666, 0.49000549, -3.61792599)
STATA_RE_EXPOSED = (0.53749628, 0.26188563, -6.13070223)


def _frame(seed: int = 7701) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    panels, periods = 40, 8
    entity = np.repeat(np.arange(panels), periods)
    time = np.tile(np.arange(1, periods + 1), panels)
    n = entity.size
    x = rng.normal(size=n)
    exposure = rng.uniform(0.5, 2.0, size=n)
    counts = rng.poisson(np.exp(0.3 + 0.5 * x) * exposure).astype(float)
    return pd.DataFrame(
        {
            "cnt": counts,
            "x": x,
            "expo": exposure,
            "off": np.log(exposure),
            "ent": entity,
            "per": time,
        }
    )


def _fit(method: str, **kwargs):
    return ws.PanelPoisson.from_formula(
        "cnt ~ x", _frame(), entity="ent", time="per", method=method, **kwargs
    ).fit()


def test_fe_without_exposure_matches_stata() -> None:
    params = np.asarray(_fit("fe").params, dtype=float)
    assert float(params[0]) == pytest.approx(STATA_FE, rel=1e-6)


def test_fe_with_exposure_matches_stata() -> None:
    """The decisive case: the exposure does NOT cancel in the conditional likelihood."""

    params = np.asarray(_fit("fe", exposure="expo").params, dtype=float)
    assert float(params[0]) == pytest.approx(STATA_FE_EXPOSED, rel=1e-6)


def test_re_without_exposure_matches_stata() -> None:
    params = np.asarray(_fit("re").params, dtype=float)
    expected = STATA_RE
    # Package order is (x, _cons, lnalpha); Stata prints (_cons, x, lnalpha).
    values = sorted(round(float(v), 6) for v in params)
    assert values == pytest.approx(sorted(round(v, 6) for v in expected), rel=1e-5)


def test_re_with_exposure_matches_stata() -> None:
    params = np.asarray(_fit("re", exposure="expo").params, dtype=float)
    values = sorted(round(float(v), 6) for v in params)
    assert values == pytest.approx(sorted(round(v, 6) for v in STATA_RE_EXPOSED), rel=1e-5)


@pytest.mark.parametrize("method", ["fe", "re"])
def test_exposure_and_offset_give_the_same_coefficients(method: str) -> None:
    """`exposure(expo)` == `offset(log(expo))`, as in the non-panel family."""

    by_exposure = np.asarray(_fit(method, exposure="expo").params, dtype=float)
    by_offset = np.asarray(_fit(method, offset="off").params, dtype=float)
    np.testing.assert_allclose(by_offset, by_exposure, rtol=1e-9)


@pytest.mark.parametrize(
    "method,kwargs,expected",
    [
        ("fe", {"exposure": "expo"}, "ln(expo)"),
        ("fe", {"offset": "off"}, "off"),
        ("re", {"exposure": "expo"}, "ln(expo)"),
        ("re", {"offset": "off"}, "off"),
    ],
)
def test_e_offset_reports_statas_spelling(method, kwargs, expected) -> None:
    assert _fit(method, **kwargs).e["offset"] == expected


def test_the_offset_macro_is_absent_without_the_option() -> None:
    """ABSENT, not empty: `"offset" in e` must be False for an unshifted fit."""

    assert "offset" not in _fit("fe").e
    assert "offset" not in _fit("re").e


def test_exposure_actually_changes_the_fit() -> None:
    """A guard: if the option were parsed and dropped these would coincide."""

    plain = float(np.asarray(_fit("fe").params, dtype=float)[0])
    exposed = float(np.asarray(_fit("fe", exposure="expo").params, dtype=float)[0])
    assert abs(exposed - plain) > 1e-3


def test_exposure_and_offset_together_are_refused() -> None:
    with pytest.raises(ConsistencyError, match="alternatives|together"):
        _fit("re", exposure="expo", offset="off")


def test_an_unknown_exposure_column_is_refused_by_name() -> None:
    with pytest.raises(ConsistencyError, match="not in the data"):
        _fit("re", exposure="nope")


def test_a_non_positive_exposure_is_refused() -> None:
    """`ln(exposure)` enters the predictor, so a non-positive value is unusable."""

    frame = _frame()
    frame["bad"] = 0.0
    with pytest.raises(ConsistencyError, match="strictly positive|log"):
        ws.PanelPoisson.from_formula(
            "cnt ~ x", frame, entity="ent", time="per", exposure="bad"
        ).fit()
