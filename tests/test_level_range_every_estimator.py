"""``level`` outside Stata's ``[10, 99.99]`` must be refused by EVERY estimator, not just the wrapped ones.

Round 183 found that ``level=1.5`` slipped through as a 1.5% interval and fixed ``_level.normalize_level`` plus
``_DiscreteBase.fit``. That was two of at least three validation sites, so this round looked for the rest.

THE STRUCTURAL CAUSE: ``_level.add_level_option`` is a decorator that injects ``level`` into a class's ``fit`` -- but
it returns the class UNTOUCHED when the signature already declares the parameter (its own anti-double-wrap guard).
Twenty-one classes declare ``level`` themselves, so the decorator never validates them, and the only check left was
``StataResults``' ``0 < fraction < 1``, which admits 1.5%.

MEASURED after round 183, BEFORE this fix, on ``level=1.5``::

    Logit / Poisson / NegativeBinomial   ValueError    (fixed last round, via _DiscreteBase.fit)
    Regress / OLS / Areg / FEOLS / Newey ACCEPTED       (this round's target)

FIX: apply Stata's range inside ``StataResults``, which every fit result passes through regardless of which
validation path its estimator took. MEASURED on StataNow 19.5: ``level(10)`` and ``level(99.99)`` are accepted;
``level(9.99)``, ``level(100)`` and ``level(1.5)`` are r(198) "level() must be between 10 and 99.99 inclusive".

Choosing the lowest common point matters here: the estimator-level checks could each be forgotten again, but every
result object is constructed in one place.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5 boundary values.
ACCEPTED = (10, 95, 99.99, 0.95, 0.50)
REFUSED = (1.5, 9.99, 100, 150, -0.5, 0.0, 1.0)


def _frame(seed: int = 8801, n: int = 120) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    return pd.DataFrame(
        {
            "y": y,
            "x": x,
            "g": np.repeat(np.arange(12), n // 12),
        }
    )


def _builders() -> dict:
    frame = _frame()
    return {
        "Regress": lambda **k: ws.Regress.from_formula("y ~ x", frame).fit(**k),
        "OLS": lambda **k: ws.OLS.from_formula("y ~ x", frame).fit(**k),
        "Areg": lambda **k: ws.Areg.from_formula("y ~ x", frame, absorb="g").fit(**k),
        "FEOLS": lambda **k: ws.FEOLS.from_formula("y ~ x | g", frame).fit(**k),
        "Newey": lambda **k: ws.Newey.from_formula("y ~ x", frame, lag=2).fit(**k),
    }


@pytest.mark.parametrize("name", list(_builders()))
def test_the_estimator_refuses_a_level_below_stat_as_floor(name: str) -> None:
    """`level=1.5` was accepted and produced a 1.5% interval -- a near-zero-width table Stata refuses outright."""

    build = _builders()[name]
    with pytest.raises(ValueError, match="level"):
        build(level=1.5)


@pytest.mark.parametrize("name", list(_builders()))
def test_the_estimator_refuses_a_level_above_stat_as_ceiling(name: str) -> None:
    build = _builders()[name]
    with pytest.raises(ValueError, match="level"):
        build(level=100)


@pytest.mark.parametrize("name", list(_builders()))
def test_the_estimator_accepts_the_boundaries_stata_accepts(name: str) -> None:
    """10 and 99.99 are both legal in Stata, so refusing them would be the opposite error."""

    build = _builders()[name]
    for level in (10, 99.99):
        result = build(level=level)
        assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))


def test_the_range_is_applied_at_the_result_object() -> None:
    """The single point every fit passes through -- asserted directly, so a new estimator cannot opt out."""

    from westata.results.base import StataResults

    with pytest.raises(ValueError, match="10 and 99.99"):
        StataResults(
            params=np.zeros(2),
            param_names=["a", "b"],
            cov=np.eye(2),
            resid=np.zeros(10),
            fittedvalues=np.zeros(10),
            nobs=10,
            df_resid=8,
            df_model=2,
            dist="z",
            model_name="probe",
            cov_type="nonrobust",
            e={},
            level=1.5,
        )


def test_the_boundaries_are_inclusive() -> None:
    """Stata's message says "between 10 and 99.99 INCLUSIVE", so both ends must pass and their neighbours must not."""

    from westata.results.base import StataResults

    def build(level: float):
        return StataResults(
            params=np.zeros(2),
            param_names=["a", "b"],
            cov=np.eye(2),
            resid=np.zeros(10),
            fittedvalues=np.zeros(10),
            nobs=10,
            df_resid=8,
            df_model=2,
            dist="z",
            model_name="probe",
            cov_type="nonrobust",
            e={},
            level=level,
        )

    for level in ACCEPTED:
        build(level)
    for level in REFUSED:
        with pytest.raises(ValueError, match="level"):
            build(level)


def test_a_percentage_and_its_fraction_agree() -> None:
    """`level=95` and `level=0.95` are the same request, so the stored fraction must coincide."""

    frame = _frame()
    by_percentage = ws.Regress.from_formula("y ~ x", frame).fit(level=95)
    by_fraction = ws.Regress.from_formula("y ~ x", frame).fit(level=0.95)
    np.testing.assert_allclose(
        np.asarray(by_percentage.conf_int(), dtype=float),
        np.asarray(by_fraction.conf_int(), dtype=float),
        rtol=0.0,
        atol=0.0,
    )


def test_the_error_message_names_the_range_and_the_value() -> None:
    """A rejection that does not say what was wrong sends the caller guessing between a fraction and a percentage."""

    frame = _frame()
    with pytest.raises(ValueError) as caught:
        ws.Regress.from_formula("y ~ x", frame).fit(level=1.5)
    message = str(caught.value)
    assert "10" in message and "99.99" in message
    assert "1.5" in message
