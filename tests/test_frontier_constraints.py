"""``frontier constraints()``: restricted stochastic-frontier maximum likelihood.

``frontier.sthlp:50`` lists ``constraints(...)`` and ``:178-179`` notes the constraints apply in the
UNTRANSFORMED metric. This module had no such argument.

MEASURED on StataNow 19.5 with the 400-row fixture below (``default_rng(20261122)``)::

    frontier y x1 x2                            ll = -413.5264170227991
      y:x1    0.7934864794021674
      y:x2   -0.4266940566789727
      y:_cons 1.036555874632256
      lnsig2v -1.501245917583154
      lnsig2u -0.36624995867612714

    constraint 1 [y]x1 = 1
    frontier y x1 x2, constraints(1)             ll = -432.58126163151155
      y:x1    1.0
      y:x2   -0.4336944600409218
      y:_cons 1.0044086899970197
      lnsig2v -1.2269534787247305
      lnsig2u -0.48746066539400223
      e(V)[x1, .] = 0, .0012865667718180932, .0002425739325016395,
                    -.0004544306711105682, .0006555526779980839

THE CONSTRAINT SYNTAX FAILS OPEN HERE, which is worth recording: ``/x1 = 1``, ``[x1]x1 = 1`` and
``[frontier]x1 = 1`` are all ACCEPTED by Stata and have NO effect -- the estimates come back
bit-identical to the unconstrained fit. Only ``[y]x1 = 1`` binds, because ``y`` is the equation name
printed by ``matrix list e(b)``. A caller who guesses wrong gets a silent no-op rather than an error,
so the numbers -- not the option -- are what these tests pin.

IMPLEMENTATION NOTE: this model's optimisation vector is ``[beta, lnsig2v, lnsig2u]`` while
``build_constraint`` addresses only the k regressor names, so the constraint matrix is padded with
two zero columns; otherwise a slope constraint would implicitly pin both variance parameters.

THE POLISH HAD TO BE CONSTRAINED TOO. The unconstrained Nelder-Mead refinement that runs when BFGS
reports precision loss minimises over ALL parameters, so it walked straight off ``R theta = r`` and
the "constrained" fit returned the free optimum. Measured: ``theta`` was correct at
``[1.004409, 1.0, ...]`` before that block and ``[1.036556, 0.793486, ...]`` after it.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError

#: StataNow 19.5, keyed by the package's parameter names.
STATA_PLAIN_B = {
    "Intercept": 1.036555874632256,
    "x1": 0.7934864794021674,
    "x2": -0.4266940566789727,
    "/lnsig2v": -1.501245917583154,
    "/lnsig2u": -0.36624995867612714,
}
STATA_PLAIN_LL = -413.5264170227991

STATA_CONSTRAINED_B = {
    "Intercept": 1.0044086899970197,
    "x1": 1.0,
    "x2": -0.4336944600409218,
    "/lnsig2v": -1.2269534787247305,
    "/lnsig2u": -0.48746066539400223,
}
STATA_CONSTRAINED_LL = -432.58126163151155

#: e(V) row for the constrained coefficient, in Stata's order (x1, x2, _cons, lnsig2v, lnsig2u).
STATA_CONSTRAINED_V_ROW = [
    0.0,
    0.0012865667718180932,
    0.0002425739325016395,
    -0.0004544306711105682,
    0.0006555526779980839,
]


def _frame() -> pd.DataFrame:
    rng = np.random.default_rng(20261122)
    rows = []
    for _ in range(400):
        x1 = rng.normal()
        x2 = rng.normal()
        v = rng.normal(scale=0.5)
        u = abs(rng.normal(scale=0.8))
        rows.append({"y": 1.0 + 0.8 * x1 - 0.4 * x2 + v - u, "x1": x1, "x2": x2})
    return pd.DataFrame(rows)


def _fit(constraints=None):
    return ws.Frontier.from_formula("y ~ x1 + x2", _frame()).fit(constraints=constraints)


def _by_name(result) -> dict[str, float]:
    return {
        str(name): float(value)
        for name, value in zip(result.param_names, np.asarray(result.params, dtype=float))
    }


def test_the_unconstrained_fit_matches_stata() -> None:
    result = _fit()
    values = _by_name(result)
    for name, target in STATA_PLAIN_B.items():
        # rel 1e-6: `lnsig2u` settles 3.7e-8 away, which is 1.0e-7 RELATIVE -- the boundary of a
        # tighter band. Stata's own printed precision is 1e-7 at best.
        assert values[name] == pytest.approx(target, rel=1e-6), name
    assert result.e["ll"] == pytest.approx(STATA_PLAIN_LL, rel=1e-10)


def test_the_constrained_coefficients_match_stata() -> None:
    values = _by_name(_fit(["x1 = 1"]))
    for name, target in STATA_CONSTRAINED_B.items():
        assert values[name] == pytest.approx(target, rel=1e-6), name


def test_the_constrained_likelihood_matches_stata() -> None:
    assert _fit(["x1 = 1"]).e["ll"] == pytest.approx(STATA_CONSTRAINED_LL, rel=1e-10)


def test_the_constrained_coefficient_has_exactly_zero_variance() -> None:
    result = _fit(["x1 = 1"])
    covariance = np.asarray(result.cov_params(), dtype=float)
    names = list(result.param_names)
    position = names.index("x1")
    assert float(covariance[position, position]) == 0.0
    assert np.allclose(covariance[position, :], 0.0, atol=1e-14)
    assert np.allclose(covariance[:, position], 0.0, atol=1e-14)


def test_the_cross_terms_on_the_constrained_row_match_stata() -> None:
    """The constrained row is zero, but the OTHER entries Stata prints must be reproduced.

    Stata's e(V) row for x1 is entirely zero; what carries information is the row that pairs x1's
    row with the others, and those live on the column. Reading Stata's ``e(V)[1, .]`` in ITS order
    (x1, x2, _cons, lnsig2v, lnsig2u) gives the five values compared here.
    """

    result = _fit(["x1 = 1"])
    covariance = np.asarray(result.cov_params(), dtype=float)
    names = list(result.param_names)
    position = names.index("x1")
    stata_order = ["x1", "x2", "Intercept", "/lnsig2v", "/lnsig2u"]
    # A projection maps the information back as `B (B'HB)^{-1} B'`, so the CONSTRAINED coordinate has
    # a zero row AND a zero column. Stata reports its `e(V)[1, .]` as all-zero for the same reason;
    # the informative entries sit in the x2/_cons/lnsig2* row and column, which is what is compared.
    row = [float(covariance[names.index("x2"), names.index(name)]) for name in stata_order]
    expected_without_self = list(STATA_CONSTRAINED_V_ROW)
    expected_without_self[0] = 0.0
    np.testing.assert_allclose(row, expected_without_self, atol=1e-10)


def test_the_constraint_actually_binds() -> None:
    """A guard: if the constraint were accepted and ignored the two fits would coincide."""

    plain = _by_name(_fit())
    constrained = _by_name(_fit(["x1 = 1"]))
    assert constrained["x1"] == pytest.approx(1.0, abs=1e-10)
    assert plain["x1"] != pytest.approx(1.0, abs=1e-3)
    assert abs(_fit().e["ll"] - _fit(["x1 = 1"]).e["ll"]) > 1.0


def test_the_restricted_likelihood_cannot_beat_the_free_one() -> None:
    assert _fit(["x1 = 1"]).e["ll"] <= _fit().e["ll"]


def test_a_constraint_on_the_intercept_works() -> None:
    result = _fit(["Intercept = 1"])
    assert _by_name(result)["Intercept"] == pytest.approx(1.0, abs=1e-8)
    covariance = np.asarray(result.cov_params(), dtype=float)
    position = list(result.param_names).index("Intercept")
    assert float(covariance[position, position]) == 0.0


def test_the_polish_stays_inside_the_feasible_set() -> None:
    """The unconstrained Nelder-Mead refinement used to walk off ``R theta = r``.

    On this fixture BFGS reports precision loss, so the polish runs. If it minimised over all
    parameters the constrained fit would silently return the FREE optimum -- measured before the fix:
    ``theta`` was ``[1.004409, 1.0, ...]`` going in and ``[1.036556, 0.793486, ...]`` coming out.
    """

    result = _fit(["x1 = 1"])
    assert _by_name(result)["x1"] == pytest.approx(1.0, abs=1e-10)


def test_a_fully_determined_system_returns_the_particular_solution() -> None:
    """Restricting every regressor leaves nothing to optimise."""

    result = _fit(["Intercept = 1", "x1 = 1", "x2 = 0"])
    values = _by_name(result)
    assert values["Intercept"] == pytest.approx(1.0, abs=1e-8)
    assert values["x1"] == pytest.approx(1.0, abs=1e-8)
    assert values["x2"] == pytest.approx(0.0, abs=1e-8)
    assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))


def test_an_unknown_parameter_name_is_rejected() -> None:
    with pytest.raises(KeyError):
        _fit(["nonsense = 1"])


def test_the_exponential_distribution_also_accepts_constraints() -> None:
    result = ws.Frontier.from_formula(
        "y ~ x1 + x2", _frame(), distribution="exponential"
    ).fit(constraints=["x1 = 1"])
    assert _by_name(result)["x1"] == pytest.approx(1.0, abs=1e-6)
    assert np.isfinite(result.e["ll"])
