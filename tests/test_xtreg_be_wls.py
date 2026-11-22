"""``xtreg, be wls``: reweight the entity means by their period count.

``xtreg.sthlp:148`` lists ``wls`` for the BETWEEN estimator. This adapter had no such argument, so
``fit(wls=True)`` raised ``TypeError``.

MEASURED on StataNow 19.5 with an UNBALANCED panel (15 units x 8 periods, 15 x 4 -- balance matters,
because on a balanced panel reweighting is a no-op and the option is invisible)::

    xtreg y x1 x2, be          b = 0.29171078, -0.45140514, 0.94089462
                               se = 0.13280177, 0.14066192, 0.05833088
    xtreg y x1 x2, be wls      b = 0.33014506, -0.45393198, 0.96777749
                               se = 0.11543518, 0.13324254, 0.05112003

``linearmodels.BetweenOLS.fit(reweight=True)`` reproduces the wls numbers bit-for-bit and
``reweight=False`` the plain ones, so Stata's ``wls`` IS ``reweight``: each entity mean is weighted by
the number of periods that entity contributes, so short panels stop dominating a regression that has
one row per entity.

``wls`` is REFUSED on ``xtreg, re``, where Stata has no such option.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError

#: StataNow 19.5, in Stata's order (x1, x2, _cons).
STATA_PLAIN_B = [0.29171078, -0.45140514, 0.94089462]
STATA_PLAIN_SE = [0.13280177, 0.14066192, 0.05833088]
STATA_WLS_B = [0.33014506, -0.45393198, 0.96777749]
STATA_WLS_SE = [0.11543518, 0.13324254, 0.05112003]

_ORDER = ("x1", "x2", "Intercept")


def _unbalanced(seed: int = 1103) -> pd.DataFrame:
    """15 units with 8 periods and 15 with 4 -- the unbalance is what makes `wls` observable."""

    rng = np.random.default_rng(seed)
    rows = []
    for entity in range(30):
        periods = 8 if entity % 2 == 0 else 4
        for period in range(1, periods + 1):
            x1 = rng.normal()
            x2 = rng.normal()
            y = (
                1.0
                + 0.5 * x1
                - 0.3 * x2
                + rng.normal(scale=0.6)
                + rng.normal() * 0.5
            )
            rows.append({"y": y, "x1": x1, "x2": x2, "entity": entity, "period": period})
    return pd.DataFrame(rows)


def _fit(wls: bool = False):
    return ws.PanelRegressBE.from_formula(
        "y ~ x1 + x2", _unbalanced(), entity="entity", time="period"
    ).fit(wls=wls)


def _ordered(result):
    names = list(result.param_names)
    positions = [names.index(name) for name in _ORDER]
    params = np.asarray(result.params, dtype=float)[positions]
    errors = np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))[positions]
    return params, errors


def test_the_fixture_is_unbalanced() -> None:
    """A guard on the fixture: on a balanced panel `wls` would be a no-op and prove nothing."""

    sizes = _unbalanced().groupby("entity").size()
    assert set(sizes.unique()) == {4, 8}


def test_the_plain_between_fit_matches_stata() -> None:
    params, errors = _ordered(_fit())
    np.testing.assert_allclose(params, STATA_PLAIN_B, rtol=1e-7)
    np.testing.assert_allclose(errors, STATA_PLAIN_SE, rtol=1e-7)


def test_wls_coefficients_match_stata() -> None:
    params, _ = _ordered(_fit(wls=True))
    np.testing.assert_allclose(params, STATA_WLS_B, rtol=1e-7)


def test_wls_standard_errors_match_stata() -> None:
    _, errors = _ordered(_fit(wls=True))
    np.testing.assert_allclose(errors, STATA_WLS_SE, rtol=1e-7)


def test_wls_actually_changes_the_estimate() -> None:
    """A guard: if the flag were accepted and ignored the two fits would coincide."""

    plain, _ = _ordered(_fit())
    weighted, _ = _ordered(_fit(wls=True))
    assert np.max(np.abs(plain - weighted)) > 1e-3


def test_the_entity_count_is_unchanged_by_wls() -> None:
    """Reweighting the means does not change how many means there are."""

    assert _fit().e["N"] == _fit(wls=True).e["N"]


def test_wls_is_a_no_op_on_a_balanced_panel() -> None:
    """Every entity contributes the same weight, so the two fits must coincide exactly."""

    rng = np.random.default_rng(11)
    rows = []
    for entity in range(20):
        for period in range(1, 6):
            x1 = rng.normal()
            rows.append(
                {"y": 1.0 + 0.5 * x1 + rng.normal(scale=0.5), "x1": x1,
                 "entity": entity, "period": period}
            )
    frame = pd.DataFrame(rows)
    model = ws.PanelRegressBE.from_formula(
        "y ~ x1", frame, entity="entity", time="period"
    )
    plain = np.asarray(model.fit().params, dtype=float)
    weighted = np.asarray(model.fit(wls=True).params, dtype=float)
    np.testing.assert_allclose(weighted, plain, rtol=1e-10)


def test_wls_is_refused_on_the_random_effects_estimator() -> None:
    """Stata's ``xtreg, re`` has no ``wls``; refusing keeps the option from being silently ignored."""

    with pytest.raises(UnsupportedError, match="wls"):
        ws.PanelRegressRE.from_formula(
            "y ~ x1 + x2", _unbalanced(), entity="entity", time="period"
        ).fit(wls=True)


def test_the_default_is_the_plain_between_fit() -> None:
    default = np.asarray(_fit().params, dtype=float)
    explicit = np.asarray(_fit(wls=False).params, dtype=float)
    np.testing.assert_allclose(default, explicit, rtol=1e-14)
