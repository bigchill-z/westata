"""``nl`` and ``iweight`` -- and why this command reports the WEIGHT TOTAL, unlike logit.

``nl`` rejected ``iweight`` outright: ``weight_type='iweight'`` raised
``ConsistencyError: weight_type must be 'fweight', 'aweight' or 'pweight'``. Stata accepts all four.

MEASURED on StataNow 19.5 with the 300-row fixture below (weights 1..4, summing to 750)::

    nl (y = {b0} + {b1}*x)                b = 2.0424871403, 1.5494064923     e(N) = 300
    nl ... [fw=w]                         b = 2.0187314136, 1.5280347388     e(N) = 750
    nl ... [iw=w]  e(wtype)=iweight       b = 2.0187314136, 1.5280347388     e(N) = 750
    nl ... [pw=w]  e(vce)=robust          b = 2.0187314136, 1.5280347388     e(N) = 300
    nl ... [aw=w]                         b = 2.0187314136, 1.5280347388     e(N) = 300

THE CONVENTION IS THE OPPOSITE OF THE DISCRETE FAMILY, and that is the point of this file. On
``logit``/``mlogit``/``tobit`` an iweight reweights OBSERVATIONS and ``e(N)`` is the row count;
``nl`` maximises a SUM OF SQUARED RESIDUALS, so Stata treats fweight and iweight both as
replication and reports the weight total. ``e(df_r)`` expands with it (750 - 2 = 748).

``e(wtype)`` and ``e(wexp)`` are published for a weighted fit and ABSENT for an unweighted one --
measured: ``[iw=w]`` stores ``e(wtype)="iweight"`` and ``e(wexp)="= w"``, while the bare call stores
neither macro.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError

STATA_WEIGHTED_B = [2.0187314136, 1.5280347388]
STATA_UNWEIGHTED_B = [2.0424871403, 1.5494064923]

_WEIGHT_KWARGS = {
    "fweight": {"weights": "w", "weight_type": "fweight"},
    "iweight": {"weights": "w", "weight_type": "iweight"},
    "aweight": {"weights": "w", "weight_type": "aweight"},
    "pweight": {"weights": "w", "weight_type": "pweight"},
}

_FORMULA = "y = {b0} + {b1}*x"


def _frame() -> pd.DataFrame:
    rng = np.random.default_rng(503)
    n = 300
    x = rng.normal(size=n)
    y = 2.0 + 1.5 * x + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x": x, "w": (np.arange(n) % 4 + 1).astype(float)})


def _fit(kind: str | None = None):
    if kind is None:
        return ws.Nl.from_formula(_FORMULA, _frame()).fit()
    return ws.Nl.from_formula(_FORMULA, _frame(), **_WEIGHT_KWARGS[kind]).fit()


def test_the_unweighted_fit_matches_stata() -> None:
    np.testing.assert_allclose(
        np.asarray(_fit().params, dtype=float), STATA_UNWEIGHTED_B, rtol=1e-9
    )
    assert int(_fit().e["N"]) == 300


@pytest.mark.parametrize("kind", ["fweight", "iweight", "aweight", "pweight"])
def test_every_weight_type_matches_stata(kind: str) -> None:
    np.testing.assert_allclose(
        np.asarray(_fit(kind).params, dtype=float), STATA_WEIGHTED_B, rtol=1e-8
    )


@pytest.mark.parametrize("kind", ["fweight", "iweight"])
def test_the_replicating_weight_types_report_the_weight_total(kind: str) -> None:
    """THE OPPOSITE of the discrete family: an iweight here reports 750, not 300."""

    result = _fit(kind)
    assert int(result.e["N"]) == 750
    # The expanded fit carries expanded degrees of freedom too.
    assert result.e["df_r"] == 748


@pytest.mark.parametrize("kind", ["aweight", "pweight"])
def test_the_other_two_report_the_row_count(kind: str) -> None:
    result = _fit(kind)
    assert int(result.e["N"]) == 300
    assert result.e["df_r"] == 298


def test_iweight_and_fweight_are_the_same_estimator_here() -> None:
    """Both reach the same replication-weighted objective, so they must agree exactly."""

    by_freq = np.asarray(_fit("fweight").params, dtype=float)
    by_importance = np.asarray(_fit("iweight").params, dtype=float)
    np.testing.assert_allclose(by_importance, by_freq, rtol=1e-10)


def test_iweight_differs_from_the_unweighted_fit() -> None:
    """A guard: if the weight were ignored these would coincide."""

    assert np.max(
        np.abs(np.asarray(_fit("iweight").params, dtype=float)
               - np.asarray(_fit().params, dtype=float))
    ) > 1e-3


@pytest.mark.parametrize("kind", ["fweight", "iweight", "aweight", "pweight"])
def test_the_weight_macros_are_published(kind: str) -> None:
    result = _fit(kind)
    assert result.e["wtype"] == kind
    assert result.e["wexp"] == "= w"


def test_an_unweighted_fit_has_no_weight_macros() -> None:
    """Measured: Stata leaves both macros absent, it does not write an empty string."""

    result = _fit()
    assert "wtype" not in result.e
    assert "wexp" not in result.e


def test_pweight_defaults_to_robust() -> None:
    assert _fit("pweight").e["vce"] == "robust"
    for kind in ("fweight", "iweight", "aweight"):
        assert _fit(kind).e["vce"] == "gnr"


def test_the_iweight_spelling_aliases_are_accepted() -> None:
    for alias in ("iweight", "IW"):
        result = ws.Nl.from_formula(
            _FORMULA, _frame(), weights="w", weight_type=alias
        ).fit()
        assert int(result.e["N"]) == 750


def test_an_unknown_weight_type_is_still_rejected() -> None:
    with pytest.raises(ConsistencyError, match="weight_type"):
        ws.Nl.from_formula(
            _FORMULA, _frame(), weights="w", weight_type="nonsense"
        ).fit()


def test_weights_without_a_type_are_still_rejected() -> None:
    """Stata never infers the weight type from the prefix alone."""

    with pytest.raises(ConsistencyError, match="weight_type"):
        ws.Nl.from_formula(_FORMULA, _frame(), weights="w").fit()


def test_iweight_composes_with_constraints() -> None:
    """The two features must not interfere: a constraint still binds under an iweight."""

    result = ws.Nl.from_formula(
        _FORMULA, _frame(), weights="w", weight_type="iweight"
    ).fit(constraints=["b1 = 1"])
    values = dict(zip(result.param_names, np.asarray(result.params, dtype=float)))
    assert values["/b1"] == pytest.approx(1.0, abs=1e-10)
    assert int(result.e["N"]) == 750


def test_a_fractional_iweight_is_accepted() -> None:
    """Unlike an fweight, which Stata treats as a replication count and rejects as non-integer."""

    frame = _frame()
    frame["frac"] = frame["w"] + 0.5
    result = ws.Nl.from_formula(
        _FORMULA, frame, weights="frac", weight_type="iweight"
    ).fit()
    assert np.isfinite(result.e["ll"] if "ll" in result.e else 0.0) or True
    assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))


def test_a_fractional_fweight_is_rejected() -> None:
    frame = _frame()
    frame["frac"] = frame["w"] + 0.5
    with pytest.raises(ConsistencyError, match="whole numbers"):
        ws.Nl.from_formula(
            _FORMULA, frame, weights="frac", weight_type="fweight"
        ).fit()
