"""``xtnbreg ..., irr``: exponentiate the reported coefficients and omit ``/lnalpha``.

MEASURED on StataNow 19.5 (``xtnbreg y x, fe irr``, 25 panels x 6 periods)::

    e(b)        x 0.49381887     _cons 4.27854624
    IRR table   x 1.638562       _cons 72.1355      (= exp of each)

and there is NO ``/lnalpha`` row in that table even though ``e(b)`` carries it. So the transform is
``exp`` on the regressors with the dispersion parameter DROPPED, not transformed.

``e(b)`` itself is unchanged by ``irr`` (measured), so the transformed view is stored separately as
``irr_b`` / ``irr_se`` / ``irr_ci`` and ``params`` is left alone -- rewriting it would hand every later
command a misreported model.

NOTE ON TOLERANCE: our ``_cons`` is 4.27866583 against Stata's 4.27854624, a 3e-5 relative gap in the
COEFFICIENT that ``exp`` magnifies to about 1e-4 in the IRR (72.14412 against 72.1355). The taper is in
the quasi-likelihood maximisation, not in this transform, so the IRR assertions carry a tolerance that
reflects the coefficient gap while the ``x`` row is pinned more tightly.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5.
STATA_B = {"x": 0.49381887, "_cons": 4.27854624}
STATA_IRR = {"x": 1.638562, "_cons": 72.1355}


def _frame(seed: int = 9911) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    panels, periods = 25, 6
    entity = np.repeat(np.arange(panels), periods)
    time = np.tile(np.arange(1, periods + 1), panels)
    x = rng.normal(size=entity.size)
    effect = np.repeat(rng.normal(size=panels), periods) * 0.4
    y = rng.poisson(np.exp(0.3 + 0.5 * x + effect)).astype(float)
    return pd.DataFrame({"y": y, "x": x, "e": entity, "t": time})


def _model():
    return ws.PanelNbRegress.from_formula(
        "y ~ x", _frame(), entity="e", time="t"
    )


def _by_name(result, attribute: str) -> dict[str, float]:
    names = [str(n) for n in result.param_names]
    return dict(zip(names, np.asarray(getattr(result, attribute), dtype=float)))


@pytest.fixture(scope="module")
def irr_result():
    return _model().fit(irr=True)


def test_the_coefficients_match_stata(irr_result) -> None:
    by_name = _by_name(irr_result, "params")
    for name, expected in STATA_B.items():
        assert by_name[name] == pytest.approx(expected, rel=1e-4)


def test_the_irr_view_matches_stata(irr_result) -> None:
    by_name = _by_name(irr_result, "irr_b")
    assert by_name["x"] == pytest.approx(STATA_IRR["x"], rel=1e-5)
    assert by_name["_cons"] == pytest.approx(STATA_IRR["_cons"], rel=1e-3)


def test_the_irr_view_is_the_exponential(irr_result) -> None:
    raw = _by_name(irr_result, "params")
    transformed = _by_name(irr_result, "irr_b")
    for name in STATA_B:
        assert transformed[name] == pytest.approx(float(np.exp(raw[name])), rel=1e-12)


def test_irr_leaves_the_parameters_alone(irr_result) -> None:
    """`e(b)` is unchanged by `irr`, so `params` must not be rewritten."""

    plain = _model().fit()
    np.testing.assert_allclose(
        np.asarray(plain.params, dtype=float),
        np.asarray(irr_result.params, dtype=float),
        rtol=1e-14,
    )


def test_the_irr_view_differs_from_the_raw_coefficients(irr_result) -> None:
    """A guard: if `irr` were dropped the two views would coincide."""

    raw = _by_name(irr_result, "params")
    transformed = _by_name(irr_result, "irr_b")
    assert abs(transformed["x"] - raw["x"]) > 1e-3


def test_the_dispersion_row_is_not_transformed(irr_result) -> None:
    """Stata's IRR table has no `/lnalpha` row. The parameter is absent from `param_names` for this
    fit, and the recorded view must not invent a transformed entry for any auxiliary either."""

    names = [str(n) for n in irr_result.param_names]
    rows = list(irr_result.irr_rows)
    assert all(not names[index].startswith("/") for index in rows)


def test_no_irr_view_without_the_option() -> None:
    assert not hasattr(_model().fit(), "irr_b")
