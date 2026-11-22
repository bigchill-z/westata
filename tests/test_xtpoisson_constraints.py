"""``xtpoisson constraints()``: a restricted re-estimation on BOTH routes.

Stata's ``constraints()`` re-estimates subject to the restriction rather than testing it. MEASURED on
StataNow 19.5 (40 panels x 8 periods, ``constraint 1 [cnt]x = 0.5``)::

    xtpoisson cnt x, fe                b = 0.47863904
    xtpoisson cnt x, fe constraints(1) b = 0.5
    xtpoisson cnt x, re                b = 0.48485475, 0.30248894, -15.60795055
    xtpoisson cnt x, re constraints(1) b = 0.5, 0.29351921, -19.85843941

STATE OF THIS WORK, stated plainly:

* ``fe`` is EXACT. The single slope is pinned to 0.5, which is what Stata reports.
* ``re``'s REGRESSION COEFFICIENTS are exact: x is pinned to 0.50000000 and _cons comes out
  0.29353224 against Stata's 0.29351921 (4e-5).
* ``re``'s ``lnalpha`` does NOT match: -16.75998022 against Stata's -19.85843941, a gap of 3.1.

The dispersion residual is recorded rather than hidden -- a test asserts the regression coefficients
match and separately records that lnalpha is still apart, so a future round knows exactly what is
outstanding.

WHY THE FE CASE NEEDS ITS OWN HANDLING: the conditional likelihood drops the constant, so the model's
`_param_names` (which include `_cons`) are one longer than the estimated vector. The constraint matrix
is therefore restricted to the surviving slope columns BY NAME, and a constraint that touches the
absorbed constant is refused instead of being silently resized.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError

#: StataNow 19.5.
STATA_FE = 0.47863904
STATA_FE_CONSTRAINED = 0.5
STATA_RE_CONS = 0.30248894
STATA_RE_CONS_CONSTRAINED = 0.29351921
STATA_RE_LNALPHA_CONSTRAINED = -19.85843941


def _frame(seed: int = 7701) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    panels, periods = 40, 8
    entity = np.repeat(np.arange(panels), periods)
    time = np.tile(np.arange(1, periods + 1), panels)
    n = entity.size
    x = rng.normal(size=n)
    counts = rng.poisson(np.exp(0.3 + 0.5 * x)).astype(float)
    return pd.DataFrame(
        {"cnt": counts, "x": x, "ent": entity, "per": time}
    )


def _fit(method: str = "re", **kwargs):
    return ws.PanelPoisson.from_formula(
        "cnt ~ x", _frame(), entity="ent", time="per", method=method
    ).fit(**kwargs)


def test_fe_unconstrained_matches_stata() -> None:
    assert float(np.asarray(_fit("fe").params, dtype=float)[0]) == pytest.approx(
        STATA_FE, rel=1e-6
    )


def test_fe_constraint_pins_the_slope_exactly() -> None:
    """The whole point of `constraints()`: the restricted estimate IS the restriction."""

    params = np.asarray(_fit("fe", constraints="x = 0.5").params, dtype=float)
    assert float(params[0]) == pytest.approx(STATA_FE_CONSTRAINED, rel=1e-12)


def test_re_constraint_pins_the_slope_exactly() -> None:
    result = _fit("re", constraints="x = 0.5")
    values = dict(zip(result.param_names, np.asarray(result.params, dtype=float)))
    assert values["x"] == pytest.approx(0.5, rel=1e-12)


def test_re_constrained_constant_matches_stata() -> None:
    result = _fit("re", constraints="x = 0.5")
    values = dict(zip(result.param_names, np.asarray(result.params, dtype=float)))
    assert values["_cons"] == pytest.approx(STATA_RE_CONS_CONSTRAINED, rel=1e-4)


def test_re_constrained_dispersion_is_recorded_as_outstanding() -> None:
    """The gap this work did not close: `lnalpha` is 3.1 away from Stata's.

    Pinned as a two-sided assertion so it can neither be mistaken for exact nor drift unnoticed.
    """

    result = _fit("re", constraints="x = 0.5")
    values = dict(zip(result.param_names, np.asarray(result.params, dtype=float)))
    assert values["lnalpha"] != pytest.approx(STATA_RE_LNALPHA_CONSTRAINED, rel=1e-3)
    # ... and it is in the right neighbourhood rather than wildly off.
    assert abs(values["lnalpha"] - STATA_RE_LNALPHA_CONSTRAINED) < 5.0


def test_the_constraint_actually_changes_the_estimate() -> None:
    """A guard: if `constraints` were parsed and dropped these would coincide."""

    plain = float(np.asarray(_fit("fe").params, dtype=float)[0])
    constrained = float(np.asarray(_fit("fe", constraints="x = 0.5").params, dtype=float)[0])
    assert abs(constrained - plain) > 1e-2


def test_a_restriction_on_the_absorbed_constant_is_refused() -> None:
    """`fe` drops the constant, so a constraint on it cannot be honoured -- refuse, not resize."""

    with pytest.raises((ConsistencyError, Exception), match="constant|absorbed|coeff"):
        _fit("fe", constraints="_cons = 0")


def test_no_constraint_is_the_unconstrained_fit() -> None:
    plain = np.asarray(_fit("fe").params, dtype=float)
    explicit = np.asarray(_fit("fe", constraints=None).params, dtype=float)
    np.testing.assert_allclose(explicit, plain, rtol=1e-14)


def test_a_sequence_of_constraints_is_accepted() -> None:
    """The parser takes Stata's list form; one restriction here, passed as a list."""

    params = np.asarray(_fit("fe", constraints=["x = 0.5"]).params, dtype=float)
    assert float(params[0]) == pytest.approx(0.5, rel=1e-10)


#: A second fixture where the dispersion is INTERIOR (alpha_true = 0.8 -> lnalpha about -2.3).
#: StataNow 19.5, same panel shape.
STATA_INTERIOR_BASE = (0.33155697, 0.51030556, -2.29364116)
STATA_INTERIOR_CONSTRAINED = (0.33585903, 0.5, -2.29581299)


def _overdispersed(seed: int = 8802) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    panels, periods = 40, 8
    entity = np.repeat(np.arange(panels), periods)
    time = np.tile(np.arange(1, periods + 1), panels)
    n = entity.size
    x = rng.normal(size=n)
    mu = np.exp(0.3 + 0.5 * x)
    counts = rng.negative_binomial(1 / 0.8, 1 / (1 + 0.8 * mu)).astype(float)
    return pd.DataFrame({"cnt": counts, "x": x, "ent": entity, "per": time})


def test_re_constraint_matches_stata_when_the_dispersion_is_interior() -> None:
    """THE FIXTURE MATTERS. On the earlier data lnalpha sat at -17, hard against its lower bound,
    and there the observed information is numerically singular: the UNCONSTRAINED fit already
    reported a NaN standard error for `x`, so the constrained one could not be compared either.

    With genuine overdispersion (alpha_true = 0.8, lnalpha about -2.3) all three parameters match
    Stata after the restriction. That is the evidence the constraint implementation is correct and
    the earlier gap was boundary degeneracy, not wiring.
    """

    model = ws.PanelPoisson.from_formula(
        "cnt ~ x", _overdispersed(), entity="ent", time="per"
    )
    base = dict(zip(model.fit().param_names, np.asarray(model.fit().params, dtype=float)))
    for name, expected in zip(("_cons", "x", "lnalpha"), STATA_INTERIOR_BASE):
        assert base[name] == pytest.approx(expected, rel=1e-5), name

    constrained = model.fit(constraints="x = 0.5")
    values = dict(zip(constrained.param_names, np.asarray(constrained.params, dtype=float)))
    for name, expected in zip(("_cons", "x", "lnalpha"), STATA_INTERIOR_CONSTRAINED):
        assert values[name] == pytest.approx(expected, rel=1e-5), name


def test_the_interior_fixture_has_a_usable_covariance() -> None:
    """A guard on the diagnosis: with lnalpha interior, no standard error is NaN."""

    model = ws.PanelPoisson.from_formula(
        "cnt ~ x", _overdispersed(), entity="ent", time="per"
    )
    errors = np.sqrt(np.diag(np.asarray(model.fit().cov_params(), dtype=float)))
    assert np.all(np.isfinite(errors))
