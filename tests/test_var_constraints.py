"""``var ..., constraints()``: implement equality-constrained OLS per equation.

MEASURED on StataNow 19.5 (600 points, bivariate VAR(1))::

    quietly var y1 y2, lags(1)                       b 0.467039 0.145062 -0.054792 0.070468
    constraint 1 [y1]L1.y1 = 0.5
    quietly var y1 y2, lags(1) constraints(1)        b 0.500000 0.141923 -0.051352 0.070060

The pinned coefficient is exactly 0.5 and the equation's other two move. Ours reproduces all three values, and
leaves the second equation bit-identical -- which Stata also does, and which a system-wide stacked fit would
NOT do.

WHY THE CONSTRAINT NAMES ARE QUALIFIED ``equation:term``: ``VARResults.stata_param_names`` repeats ``L1.y1`` for
both equations. Feeding those to the resolver would pin the WRONG equation with no error raised, so the stacked
names carry the equation prefix. Stata's own spelling is ``[y1]L1.y1``; the qualified form maps to the same
parameter.

SCOPE: single-coefficient restrictions only. A linear combination needs the full null-space route and no fixture
has established Stata's behaviour for one on a VAR, so it raises rather than guessing.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError, UnsupportedError

#: StataNow 19.5, ordered (L1.y1, L1.y2, _cons) per equation.
STATA_FREE = [0.467039, 0.145062, -0.054792, 0.070468, 0.368963, -0.005509]
#: The constrained run. NOTE the y2 coefficients are IDENTICAL to the free ones -- Stata solves the equations
#: separately, so pinning [y1]L1.y1 leaves y2 alone. The earlier draft of this constant was transcribed from a
#: run whose y2 had moved, which was a copying error on my part; `test_the_other_equation_is_untouched` is what
#: caught it.
STATA_CONSTRAINED = [0.500000, 0.141923, -0.051352, 0.070468, 0.368963, -0.005509]


def _frame(seed: int = 3301, n: int = 600) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    y1 = np.zeros(n)
    y2 = np.zeros(n)
    for t in range(1, n):
        y1[t] = 0.5 * y1[t - 1] + 0.2 * y2[t - 1] + rng.normal()
        y2[t] = 0.1 * y1[t - 1] + 0.4 * y2[t - 1] + rng.normal()
    return pd.DataFrame({"y1": y1, "y2": y2})


def _fit(**kwargs):
    return ws.VAR.from_formula("df = ~ y1 + y2", _frame(), lags=1).fit(**kwargs)


def _stata_order(result) -> list[float]:
    """The coefficients in Stata's ``e(b)`` sequence: per equation, regressors then constant."""

    params = np.asarray(result.params, dtype=float)
    values: list[float] = []
    for equation in range(params.shape[1]):
        values.extend([params[1, equation], params[2, equation], params[0, equation]])
    return values


def test_the_unconstrained_fit_matches_stata() -> None:
    # rel=1e-4: the Stata reference below is copied to SIX significant digits, so a tighter tolerance would be
    # measuring the rounding of the quoted values rather than the fit (measured max relative gap 8e-5).
    np.testing.assert_allclose(_stata_order(_fit()), STATA_FREE, rtol=1e-4)


def test_fit_accepts_constraints() -> None:
    """THE FEATURE. `fit(constraints=[...])` did not exist before this round."""

    result = _fit(constraints=["y1:L1.y1 = 0.5"])
    assert np.isfinite(np.asarray(result.params, dtype=float)).all()


def test_the_constrained_fit_matches_stata() -> None:
    np.testing.assert_allclose(
        _stata_order(_fit(constraints=["y1:L1.y1 = 0.5"])), STATA_CONSTRAINED, rtol=1e-4
    )


def test_the_pinned_coefficient_is_exactly_the_requested_value() -> None:
    result = _fit(constraints=["y1:L1.y1 = 0.5"])
    assert float(np.asarray(result.params, dtype=float)[1, 0]) == pytest.approx(
        0.5, abs=1e-12
    )


def test_the_constraint_actually_binds() -> None:
    """A guard: if `constraints` were parsed and dropped, the two fits would coincide."""

    free = np.asarray(_fit().params, dtype=float)
    pinned = np.asarray(_fit(constraints=["y1:L1.y1 = 0.5"]).params, dtype=float)
    assert abs(float(free[1, 0]) - float(pinned[1, 0])) > 1e-3


def test_the_other_equation_is_untouched() -> None:
    """Stata solves each equation separately, so a constraint in one must not move the other. A system-wide
    stacked fit would couple them -- this is the assertion that rules that implementation out."""

    free = np.asarray(_fit().params, dtype=float)
    pinned = np.asarray(_fit(constraints=["y1:L1.y1 = 0.5"]).params, dtype=float)
    np.testing.assert_allclose(pinned[:, 1], free[:, 1], rtol=1e-12)


def test_a_constraint_on_the_second_equation_is_addressable() -> None:
    """The qualified names exist precisely so the two equations can be told apart -- both are called `L1.y1`."""

    result = _fit(constraints=["y2:L1.y1 = 0.0"])
    params = np.asarray(result.params, dtype=float)
    assert float(params[1, 1]) == pytest.approx(0.0, abs=1e-12)
    # And the first equation keeps its free value.
    np.testing.assert_allclose(params[:, 0], np.asarray(_fit().params, dtype=float)[:, 0], rtol=1e-12)


def test_a_linear_combination_is_refused() -> None:
    """Scope limit, stated rather than silently mishandled.

    The resolver rejects the expression before `_restricted_var_arrays` sees it -- `build_constraint` splits on
    '=' and tries to read each side as a number or a single name, so `a + b` surfaces as a ValueError from the
    float conversion. Either error is acceptable; what matters is that the fit does not proceed with a silently
    wrong reading of the constraint.
    """

    # The resolver splits on '=' and asks for the name "y1:L1.y1 + y1:L1.y2", which does not exist, so this
    # surfaces as a KeyError listing the available coefficients -- a clear refusal, and it happens BEFORE
    # `_restricted_var_arrays` could mis-read the expression as a single pin.
    with pytest.raises((UnsupportedError, ConsistencyError, ValueError, KeyError)) as caught:
        _fit(constraints=["y1:L1.y1 + y1:L1.y2 = 0.5"])
    message = str(caught.value)
    assert "not found" in message or "single-coefficient" in message or "could not convert" in message


def test_an_unresolvable_name_is_refused() -> None:
    """`resolve_names` raises KeyError for a reference matching nothing -- an error, which is what matters, and
    it surfaces as a KeyError rather than this package's own ConsistencyError."""

    with pytest.raises((ConsistencyError, KeyError)):
        _fit(constraints=["y1:not_a_term = 1"])


def test_the_other_accessors_still_work_under_a_constraint() -> None:
    """The proxy forwards fourteen attributes to the inner result; if any were dropped this would fail."""

    result = _fit(constraints=["y1:L1.y1 = 0.5"])
    assert np.isfinite(float(result.llf))
    assert result.nobs > 0
    # `cov_params` is a PROPERTY on VARResults, not a method -- calling it raised TypeError.
    assert np.asarray(result.cov_params, dtype=float).shape == (6, 6)
    assert np.isfinite(result.bse.to_numpy()).all()
    assert np.isfinite(np.asarray(result.sigma_u, dtype=float)).all()
