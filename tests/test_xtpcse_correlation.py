"""``xtpcse ..., correlation()``: all three structures, verified against Stata.

The audit table marked ``correlation(ar1/psar1)`` as deliberately excluded. They are not: both work and
both match Stata to every printed digit. MEASURED on StataNow 19.5 (20 panels x 8 periods)::

    correlation(independent)   b 0.6483151206   1.1686210106
    correlation(ar1)           b 0.6339819363   1.1720401006
    correlation(psar1)         b 0.6382424502   1.1843103688

The three differ, so the option genuinely reaches the estimator.

``psar1`` IS NOT "``ar1`` WITH A DIFFERENT LABEL": ar1 estimates ONE common autocorrelation across panels
(``xtgls.ado`` mc1) while psar1 estimates a separate coefficient per panel (mc2), giving Omega a different
block structure. That distinction is why its coefficient sits between the independent and ar1 answers
rather than on top of ar1.

``rhotype`` composes with ``correlation(ar1)`` and moves the estimate -- asserted below, because a stored
but unused parameter is exactly the failure this repository has hit several times.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, order (x, _cons).
STATA = {
    "independent": (0.6483151206, 1.1686210106),
    "ar1": (0.6339819363, 1.1720401006),
    "psar1": (0.6382424502, 1.1843103688),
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


def _by_name(correlation: str, **kwargs) -> dict[str, float]:
    result = ws.PanelPcse.from_formula(
        "y ~ x", _frame(), entity="e", time="t", correlation=correlation, **kwargs
    ).fit()
    return dict(
        zip((str(n) for n in result.param_names), np.asarray(result.params, dtype=float))
    )


@pytest.mark.parametrize("correlation", ["independent", "ar1", "psar1"])
def test_each_correlation_matches_stata(correlation: str) -> None:
    by_name = _by_name(correlation)
    assert by_name["x"] == pytest.approx(STATA[correlation][0], rel=1e-9)
    # This package spells the constant `Intercept` and lists it FIRST; Stata prints `_cons` last.
    assert by_name["Intercept"] == pytest.approx(STATA[correlation][1], rel=1e-9)


def test_the_structures_give_different_estimates() -> None:
    """THE ASSERTION THAT PROVES THE WIRING: if any of these collapsed to another, one of the groups
    would coincide."""

    independent = _by_name("independent")["x"]
    ar1 = _by_name("ar1")["x"]
    psar1 = _by_name("psar1")["x"]
    assert abs(independent - ar1) > 1e-4
    assert abs(independent - psar1) > 1e-4
    assert abs(ar1 - psar1) > 1e-4


def test_psar1_is_not_ar1() -> None:
    """psar1 estimates a per-panel coefficient, ar1 one common one. Their coefficients must not be equal,
    and psar1 must not sit on top of ar1 (measured: 0.6382 lies between 0.6340 and 0.6483)."""

    ar1 = _by_name("ar1")["x"]
    psar1 = _by_name("psar1")["x"]
    independent = _by_name("independent")["x"]
    assert psar1 != pytest.approx(ar1, rel=1e-9)
    assert min(ar1, independent) < psar1 < max(ar1, independent)


def test_the_stored_correlation_label_is_the_requested_one() -> None:
    """`e(corr)` has to report the structure actually used, or a reader cannot tell them apart."""

    for correlation in STATA:
        result = ws.PanelPcse.from_formula(
            "y ~ x", _frame(), entity="e", time="t", correlation=correlation
        ).fit()
        assert str(result.e["corr"]).strip().lower() == correlation


def test_rhotype_moves_the_ar1_estimate() -> None:
    """The per-panel AR(1) formula must reach the estimator, not merely be stored."""

    values = {
        rhotype: _by_name("ar1", rhotype=rhotype)["x"]
        for rhotype in ("regress", "freg", "tscorr", "dw")
    }
    assert len(set(round(v, 10) for v in values.values())) == 4
    # `regress` is Stata's default and matches the reference value.
    assert values["regress"] == pytest.approx(STATA["ar1"][0], rel=1e-9)
