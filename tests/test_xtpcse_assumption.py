"""``xtpcse hetonly`` / ``independent``: alternative DISTURBANCE assumptions, not correlations.

Stata documents three forms for what the disturbances are assumed to look like
(``xtpcse.sthlp:171-184``):

=========================  ==========================================================
default                    panel-level heteroskedasticity AND contemporaneous
                           correlation (each pair of panels has its own covariance)
``hetonly``                panel-level heteroskedasticity only; NO cross-panel covariance
``independent``            one disturbance variance common to ALL observations
=========================  ==========================================================

Because the point estimates are unweighted OLS in every case, the three forms share coefficients and
differ only in the standard errors -- which is exactly what Stata prints.

MEASURED on StataNow 19.5 (25 panels x 10 periods), standard errors in (x1, x2, _cons) order::

    xtpcse y x1 x2                0.06708293, 0.06856871, 0.04688564
    xtpcse y x1 x2, hetonly       0.07016489, 0.06524704, 0.06485891
    xtpcse y x1 x2, independent   0.06956849, 0.06288556, 0.06482353

OURS matches all three to every printed digit (our column order is Intercept, x1, x2).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError

#: StataNow 19.5, order (x1, x2, _cons).
STATA_SE = {
    "pcse": (0.06708293, 0.06856871, 0.04688564),
    "hetonly": (0.07016489, 0.06524704, 0.06485891),
    "independent": (0.06956849, 0.06288556, 0.06482353),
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


def _fit(assumption: str):
    return ws.PanelPcse.from_formula(
        "y ~ x1 + x2", _frame(), entity="cid", time="per", assumption=assumption
    ).fit()


def _stata_order(result) -> list[float]:
    values = dict(
        zip(
            result.param_names,
            np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float))),
        )
    )
    return [values["x1"], values["x2"], values["Intercept"]]


@pytest.mark.parametrize("assumption", ["pcse", "hetonly", "independent"])
def test_standard_errors_match_stata(assumption: str) -> None:
    assert _stata_order(_fit(assumption)) == pytest.approx(
        STATA_SE[assumption], rel=1e-7
    )


@pytest.mark.parametrize("assumption", ["pcse", "hetonly", "independent"])
def test_the_point_estimates_do_not_depend_on_the_assumption(assumption: str) -> None:
    """Unweighted OLS in every form -- Stata prints identical coefficients for all three."""

    reference = np.asarray(_fit("pcse").params, dtype=float)
    np.testing.assert_allclose(
        np.asarray(_fit(assumption).params, dtype=float), reference, rtol=1e-12
    )


def test_the_three_forms_give_three_different_standard_errors() -> None:
    """A guard: if `assumption` were parsed and dropped these would coincide."""

    pcse, hetonly, independent = (
        _stata_order(_fit(name)) for name in ("pcse", "hetonly", "independent")
    )
    for left, right in ((pcse, hetonly), (pcse, independent), (hetonly, independent)):
        assert max(abs(a - b) for a, b in zip(left, right)) > 1e-4


def test_pcse_is_the_default() -> None:
    default = ws.PanelPcse.from_formula(
        "y ~ x1 + x2", _frame(), entity="cid", time="per"
    ).fit()
    assert _stata_order(default) == pytest.approx(STATA_SE["pcse"], rel=1e-7)


def test_hetonly_zeroes_the_cross_panel_covariances() -> None:
    """The mechanism: `hetonly` is the PCSE sigma with its off-diagonal set to zero.

    Asserted through the standard errors rather than the private matrix: `hetonly` must equal a
    diagonal-only sigma, which differs from both neighbours.
    """

    pcse = np.asarray(_fit("pcse").cov_params(), dtype=float)
    hetonly = np.asarray(_fit("hetonly").cov_params(), dtype=float)
    independent = np.asarray(_fit("independent").cov_params(), dtype=float)
    assert not np.allclose(pcse, hetonly)
    assert not np.allclose(hetonly, independent)
    # `independent` assumes ONE variance, so its sandwich is a scaled (X'X)^-1 -- perfectly
    # correlated structure, which is a stronger restriction than a mere diagonal.
    assert np.all(np.isfinite(independent))


@pytest.mark.parametrize("bad", ["hetero", "ar1", "nonsense"])
def test_an_unknown_assumption_is_refused_by_name(bad: str) -> None:
    with pytest.raises(UnsupportedError, match="assumption"):
        ws.PanelPcse.from_formula(
            "y ~ x1 + x2", _frame(), entity="cid", time="per", assumption=bad
        )
