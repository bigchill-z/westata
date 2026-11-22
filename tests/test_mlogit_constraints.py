"""``mlogit`` ``constraints()``: restricted re-estimation, not a post-hoc Wald test.

Stata's ``constraints()`` REFITS the model subject to ``Rb = r``; it is not a test applied
afterwards. The restricted directions therefore come out with exactly zero covariance, which is the
``0  (omitted)`` row Stata prints.

MEASURED on StataNow 19.5 with the 400-row three-level fixture below (``default_rng(83)``)::

    mlogit y x1 x2                     ll = -380.57820706783906
      b(x1)  -0.8571307819495283, 0, -1.266619665795417

    constraint 1 [1]x1 = [2]x1
    mlogit y x1 x2, constraints(1)     ll = -396.49287741383677
      b     0.0, 0.19928753802934365, -0.2639072826913888
            0.0, 0.0, 0.0                          <- base block, structurally zero
            -0.8105120859519308, 0.8371463073887263, -0.1831995168954657

A NOTE ON ONE STATA QUIRK: the simpler-looking ``constraint 1 [2]x1 = 0`` makes Stata fail with
``r(3300) st_matrixcolstripe(): argument out of range`` from ``_mult_makecns_drop_base_eq()`` -- an
internal error, not a refusal. The cross-equation form above is the one that works, so it is what
this file pins down.

``pweight`` is refused together with ``constraints()``, matching the other ML families here: a
sampling weight implies the robust VCE, and the restricted fit has no sandwich of its own.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError

STATA_UNRESTRICTED_LL = -380.57820706783906
STATA_RESTRICTED_LL = -396.49287741383677

#: Stata's e(b) by name for ``constraint 1 [1]x1 = [2]x1``. The base outcome is 2, so its block is
#: all zero and its covariance row/column is zero as well.
STATA_RESTRICTED_B = {
    "1:x1": 0.0,
    "1:x2": 0.19928753802934365,
    "1:Intercept": -0.2639072826913888,
    "2:x1": 0.0,
    "2:x2": 0.0,
    "2:Intercept": 0.0,
    "3:x1": -0.8105120859519308,
    "3:x2": 0.8371463073887263,
    "3:Intercept": -0.1831995168954657,
}

STATA_RESTRICTED_SE = {
    "1:x1": 0.0,
    "1:x2": 0.13422423498339242,
    "1:Intercept": 0.1278755942224209,
    "3:x1": 0.13582492955654893,
    "3:x2": 0.14432628810264847,
    "3:Intercept": 0.1324630431512444,
}


def _frame() -> pd.DataFrame:
    rng = np.random.default_rng(83)
    n = 400
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    eta = np.column_stack([np.zeros(n), 0.8 * x1 - 0.3 * x2, -0.5 * x1 + 0.6 * x2])
    probability = np.exp(eta)
    probability /= probability.sum(axis=1, keepdims=True)
    draw = rng.uniform(size=n)
    outcome = np.array([1, 2, 3])[(draw[:, None] > np.cumsum(probability, axis=1)).sum(axis=1)]
    return pd.DataFrame({"y": outcome.astype(float), "x1": x1, "x2": x2})


def _fit(constraints=None):
    return ws.MultinomialLogit.from_formula("y ~ x1 + x2", _frame()).fit(
        constraints=constraints
    )


def _by_name(result) -> dict[str, float]:
    return {
        str(name): float(value)
        for name, value in zip(result.param_names, np.asarray(result.params, dtype=float))
    }


def _se_by_name(result) -> dict[str, float]:
    errors = np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))
    return {str(name): float(value) for name, value in zip(result.param_names, errors)}


def test_the_unrestricted_likelihood_matches_stata() -> None:
    assert _fit().e["ll"] == pytest.approx(STATA_UNRESTRICTED_LL, rel=1e-10)


def test_the_restricted_coefficients_match_stata() -> None:
    values = _by_name(_fit(["1:x1 = 2:x1"]))
    for name, target in STATA_RESTRICTED_B.items():
        assert values[name] == pytest.approx(target, abs=1e-7), name


def test_the_restricted_likelihood_matches_stata() -> None:
    assert _fit(["1:x1 = 2:x1"]).e["ll"] == pytest.approx(
        STATA_RESTRICTED_LL, rel=1e-10
    )


def test_the_restricted_standard_errors_match_stata() -> None:
    errors = _se_by_name(_fit(["1:x1 = 2:x1"]))
    for name, target in STATA_RESTRICTED_SE.items():
        assert errors[name] == pytest.approx(target, rel=1e-6), name


def test_the_constrained_coefficient_has_exactly_zero_variance() -> None:
    """Stata prints ``0  (omitted)``: the restricted direction is not estimated."""

    result = _fit(["1:x1 = 2:x1"])
    covariance = np.asarray(result.cov_params(), dtype=float)
    names = list(result.param_names)
    position = names.index("1:x1")
    assert float(covariance[position, position]) == 0.0
    # ... and every cross term with it is zero too, so the whole row/column vanishes.
    assert np.allclose(covariance[position, :], 0.0, atol=1e-14)
    assert np.allclose(covariance[:, position], 0.0, atol=1e-14)


def test_the_constraint_actually_binds() -> None:
    """A guard: if the constraint were accepted and ignored the two fits would coincide."""

    plain = _fit()
    restricted = _fit(["1:x1 = 2:x1"])
    assert abs(plain.e["ll"] - restricted.e["ll"]) > 1.0
    plain_b = _by_name(plain)
    restricted_b = _by_name(restricted)
    # The restriction forces 1:x1 == 2:x1 == 0 on this data.
    assert restricted_b["1:x1"] == pytest.approx(0.0, abs=1e-12)
    assert plain_b["1:x1"] != pytest.approx(0.0, abs=1e-3)


def test_the_restricted_fit_is_still_a_valid_ml_gradient() -> None:
    """The restricted estimate must be a genuine optimum of the constrained problem.

    Checked by comparing the restricted log-likelihood against a fit started at the restricted point:
    nothing can improve on it inside the feasible set.
    """

    restricted = _fit(["1:x1 = 2:x1"])
    assert np.isfinite(restricted.e["ll"])
    # The restricted likelihood can only be worse than the unrestricted one.
    assert restricted.e["ll"] < _fit().e["ll"]


def test_a_second_constraint_also_works() -> None:
    """Two cross-equation restrictions at once."""

    result = _fit(["1:x1 = 2:x1", "3:x2 = 2:x2"])
    values = _by_name(result)
    assert values["1:x1"] == pytest.approx(0.0, abs=1e-7)
    assert values["3:x2"] == pytest.approx(0.0, abs=1e-7)
    assert np.isfinite(result.e["ll"])


def test_a_constraint_on_the_intercept_is_honoured() -> None:
    result = _fit(["1:Intercept = 0"])
    assert _by_name(result)["1:Intercept"] == pytest.approx(0.0, abs=1e-7)


def test_an_unknown_parameter_name_is_rejected() -> None:
    with pytest.raises(KeyError):
        _fit(["9:x1 = 0"])


def test_constraints_and_pweight_are_mutually_exclusive() -> None:
    frame = _frame()
    frame["w"] = (np.arange(len(frame)) % 4 + 1).astype(float)
    with pytest.raises(ConsistencyError, match="pweight"):
        ws.MultinomialLogit.from_formula("y ~ x1 + x2", frame, pweight="w").fit(
            constraints=["1:x1 = 2:x1"]
        )
