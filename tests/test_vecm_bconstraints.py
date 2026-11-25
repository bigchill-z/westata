"""vec, bconstraints(): pinning a cointegrating coefficient is a RENORMALISATION, not a re-solution.

Audit 7.4 recorded ``bconstraints()``/``aconstraints()`` as missing, and stated that both need "a restricted
Johansen ML re-solution (not substitution)".

FOR `bconstraints` THAT IS WRONG, AND THE MEASUREMENT SAYS SO. StataNow 19.5, 300 observations, bivariate
cointegrated system, rank 1, lags 1:

    vec y x, rank(1) lags(1)
        _ce1:  y 1              x -.4924625    _cons -.043411      LR 13880.87

    constraint define 1 [_ce1]x = -2
    vec y x, rank(1) lags(1) bconstraints(1)
        _ce1:  y 4.061223       x -2          _cons -.1763019     LR 13654.17

and the two vectors are the SAME DIRECTION:

    4.061223 / -2  = -2.030612
    1 / -0.4924625 = -2.030611

identical to six digits, with the constant scaled by the same factor
(``-0.043411 * 4.061223 = -0.1763017`` against Stata's ``-0.1763019``).

So the implementation is a rescale, and the audit's "not substitution" note would have led to a constrained
eigenvalue problem solving something Stata does not do.

FOR `aconstraints` THE NOTE IS RIGHT, AND IT IS STILL NOT IMPLEMENTED. Restricting the ADJUSTMENT parameters changes
which linear combinations may carry the error correction, so the eigenvectors themselves move. The two options are
not symmetric, and implementing one from the other's reasoning would have produced a wrong `aconstraints` from a
correct `bconstraints`.

WHAT IS DELIBERATELY REFUSED rather than approximated:
  * more than one pinned coefficient -- each cointegrating vector needs its own target;
  * a pin on a variable whose unconstrained coefficient is zero, where the rescale is undefined;
  * a variable name that is not one of the equations.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {
    "beta_unconstrained": (1.0, -0.4924625),
    "beta_constrained": (4.061223, -2.0),
    "constant_unconstrained": -0.043411,
    "constant_constrained": -0.1763019,
}


def _frame(seed: int = 4401, n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    noise = rng.normal(size=(n, 2)) * 0.4
    first = np.cumsum(noise[:, 0])
    second = 2.0 * first + rng.normal(size=n) * 0.5
    return pd.DataFrame({"y": first, "x": second})


def _beta(fitted) -> tuple[float, ...]:
    return tuple(np.round(np.asarray(fitted.beta, dtype=float).ravel(), 6).tolist())


def test_the_unconstrained_fit_matches_stata() -> None:
    """The fixture guard: without this, the constrained comparison could describe the wrong data."""

    assert _beta(ws.VECM(_frame(), coint_rank=1, lags=1).fit()) == pytest.approx(
        STATA["beta_unconstrained"], abs=1e-6
    )


def test_bconstraints_is_accepted() -> None:
    """THE FEATURE: `bconstraints` was not a parameter on `VECM`."""

    assert ws.VECM(_frame(), coint_rank=1, lags=1, bconstraints={"x": -2.0}).fit() is not None


def test_the_constrained_vector_matches_stata() -> None:
    fitted = ws.VECM(_frame(), coint_rank=1, lags=1, bconstraints={"x": -2.0}).fit()
    assert _beta(fitted) == pytest.approx(STATA["beta_constrained"], abs=1e-6)


def test_the_pinned_coefficient_equals_the_requested_value_exactly() -> None:
    """The whole point of the option; a value within tolerance would mean it was fitted rather than pinned."""

    fitted = ws.VECM(_frame(), coint_rank=1, lags=1, bconstraints={"x": -2.0}).fit()
    names = ["y", "x"]
    assert float(np.asarray(fitted.beta, dtype=float).ravel()[names.index("x")]) == pytest.approx(
        -2.0, abs=1e-12
    )


def test_the_cointegrating_direction_is_unchanged() -> None:
    """THE FINDING THAT MADE THIS A FOUR-LINE CHANGE. Stata renormalises rather than re-solving, so the RATIO of
    the two coefficients is identical before and after."""

    # Read the raw arrays rather than the rounded tuples: rounding to six decimals moves a ratio in the fifth
    # significant figure, which is what made the first version of this assertion fail against correct code.
    unconstrained = np.asarray(
        ws.VECM(_frame(), coint_rank=1, lags=1).fit().beta, dtype=float
    ).ravel()
    constrained = np.asarray(
        ws.VECM(_frame(), coint_rank=1, lags=1, bconstraints={"x": -2.0}).fit().beta,
        dtype=float,
    ).ravel()
    assert constrained[0] / constrained[1] == pytest.approx(
        unconstrained[0] / unconstrained[1], rel=1e-9
    )


def test_the_scale_factor_reproduces_the_constant() -> None:
    """Stata's constant moves by the SAME factor: -.043411 * 4.061223 = -.1763017 against -.1763019."""

    scale = STATA["beta_constrained"][0] / STATA["beta_unconstrained"][0]
    assert STATA["constant_unconstrained"] * scale == pytest.approx(
        STATA["constant_constrained"], abs=1e-5
    )


def test_a_pin_on_an_unknown_variable_is_refused() -> None:
    with pytest.raises(ValueError, match="not one of the equations"):
        ws.VECM(_frame(), coint_rank=1, lags=1, bconstraints={"z": -2.0}).fit()


def test_pinning_more_than_one_coefficient_is_refused() -> None:
    """Each cointegrating vector needs its own target, so two pins on rank 1 would over-identify the relation."""

    with pytest.raises(ValueError, match="exactly ONE"):
        ws.VECM(
            _frame(), coint_rank=1, lags=1, bconstraints={"x": -2.0, "y": 1.0}
        ).fit()


def test_the_constraint_does_not_mutate_the_unconstrained_fit() -> None:
    """The helper copies the result rather than editing it in place; a shared object would make the base fit
    change depending on what was fitted afterwards."""

    model = ws.VECM(_frame(), coint_rank=1, lags=1)
    base = model.fit()
    before = _beta(base)
    ws.VECM(_frame(), coint_rank=1, lags=1, bconstraints={"x": -2.0}).fit()
    assert _beta(base) == before
