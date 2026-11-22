"""``etregress constraints()``: restricted joint ML for the endogenous-treatment model.

``etregress.sthlp:98`` lists ``constraints(...)``. This module had no such argument.

MEASURED on StataNow 19.5 with the 400-row fixture below (``default_rng(211)``)::

    etregress y z2, treat(tr = z1)                    ll = -773.1540859494991
      z2      1.0102117319848636
      1.tr    0.41324761424492507
      _cons   1.003292110176142
      z1      0.7216149035486968
      _cons   0.0828767301706826
      athrho  0.013999596174924321
      lnsigma -0.058600393833298244

    constraint 1 [y]z2 = 1
    etregress y z2, treat(tr = z1) constraints(1)     ll = -773.1767194271488
      z2      1.0
      1.tr    0.4134462672535385
      _cons   1.003475464463151
      z1      0.7216276757919625
      _cons   0.08287741257036396
      athrho  0.013526245897709248
      lnsigma -0.05854723457703879

The likelihood reproduces to 1.5e-14 and the constrained coefficient is exactly 1.0 with an
entirely zero covariance row, which is Stata's ``0  (omitted)``.

The constraint language addresses the equations by name -- ``y:z2`` for the outcome equation,
``treat:z1`` for the treatment equation -- which matches this package's own ``param_names``.

``constraints()`` is ML-only and is REFUSED under the control-function method, which fits the
outcome equation in two steps and has no joint likelihood to restrict.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError

STATA_PLAIN_B = {
    "y:z2": 1.0102117319848636,
    "y:tr": 0.41324761424492507,
    "y:Intercept": 1.003292110176142,
    "treat:z1": 0.7216149035486968,
    "treat:Intercept": 0.0828767301706826,
    "/athrho": 0.013999596174924321,
    "/lnsigma": -0.058600393833298244,
}
STATA_PLAIN_LL = -773.1540859494991

STATA_CONSTRAINED_B = {
    "y:z2": 1.0,
    "y:tr": 0.4134462672535385,
    "y:Intercept": 1.003475464463151,
    "treat:z1": 0.7216276757919625,
    "treat:Intercept": 0.08287741257036396,
    "/athrho": 0.013526245897709248,
    "/lnsigma": -0.05854723457703879,
}
STATA_CONSTRAINED_LL = -773.1767194271488

_FORMULA = "y ~ z2 + treat(tr ~ z1)"


def _frame() -> pd.DataFrame:
    rng = np.random.default_rng(211)
    n = 400
    z1 = rng.normal(size=n)
    z2 = rng.normal(size=n)
    v = rng.normal(size=n)
    treated = (rng.uniform(size=n) < 1.0 / (1.0 + np.exp(-(0.2 + 0.7 * z1)))).astype(float)
    u = 0.6 * v + 0.8 * rng.normal(size=n)
    y = 1.0 + 0.9 * z2 + 0.5 * treated + u
    return pd.DataFrame({"y": y, "tr": treated, "z1": z1, "z2": z2})


def _fit(constraints=None, method: str = "ml"):
    return ws.EndogenousTreatmentRegress.from_formula(_FORMULA, _frame()).fit(
        method=method, constraints=constraints
    )


def _by_name(result) -> dict[str, float]:
    return {
        str(name): float(value)
        for name, value in zip(result.param_names, np.asarray(result.params, dtype=float))
    }


def test_the_unconstrained_fit_matches_stata() -> None:
    values = _by_name(_fit())
    for name, target in STATA_PLAIN_B.items():
        assert values[name] == pytest.approx(target, abs=1e-6), name
    assert _fit().e["ll"] == pytest.approx(STATA_PLAIN_LL, rel=1e-9)


def test_the_constrained_coefficients_match_stata() -> None:
    values = _by_name(_fit(["y:z2 = 1"]))
    for name, target in STATA_CONSTRAINED_B.items():
        assert values[name] == pytest.approx(target, abs=1e-6), name


def test_the_constrained_likelihood_matches_stata() -> None:
    assert _fit(["y:z2 = 1"]).e["ll"] == pytest.approx(
        STATA_CONSTRAINED_LL, rel=1e-10
    )


def test_the_constrained_coefficient_is_exactly_one() -> None:
    assert _by_name(_fit(["y:z2 = 1"]))["y:z2"] == pytest.approx(1.0, abs=1e-12)


def test_the_constrained_coefficient_has_exactly_zero_variance() -> None:
    """Stata's ``0  (omitted)``: the whole covariance row and column vanish."""

    result = _fit(["y:z2 = 1"])
    covariance = np.asarray(result.cov_params(), dtype=float)
    position = list(result.param_names).index("y:z2")
    assert float(covariance[position, position]) == 0.0
    assert np.allclose(covariance[position, :], 0.0, atol=1e-14)
    assert np.allclose(covariance[:, position], 0.0, atol=1e-14)


def test_the_other_variances_stay_finite() -> None:
    """Projecting the information must not zero anything but the constrained direction."""

    result = _fit(["y:z2 = 1"])
    covariance = np.asarray(result.cov_params(), dtype=float)
    names = list(result.param_names)
    constrained = names.index("y:z2")
    for index, name in enumerate(names):
        if index == constrained:
            continue
        assert float(covariance[index, index]) > 0.0, name


def test_the_constraint_actually_binds() -> None:
    """A guard: if the constraint were accepted and ignored the two fits would coincide."""

    plain = _by_name(_fit())
    constrained = _by_name(_fit(["y:z2 = 1"]))
    assert plain["y:z2"] != pytest.approx(1.0, abs=1e-3)
    assert abs(_fit().e["ll"] - _fit(["y:z2 = 1"]).e["ll"]) > 1e-4


def test_the_restricted_likelihood_cannot_beat_the_free_one() -> None:
    assert _fit(["y:z2 = 1"]).e["ll"] <= _fit().e["ll"]


def test_a_constraint_on_the_treatment_equation_works() -> None:
    """``treat:`` addresses the treatment equation, which is a separate block."""

    result = _fit(["treat:z1 = 0.5"])
    assert _by_name(result)["treat:z1"] == pytest.approx(0.5, abs=1e-8)
    covariance = np.asarray(result.cov_params(), dtype=float)
    position = list(result.param_names).index("treat:z1")
    assert float(covariance[position, position]) == 0.0


def test_a_constraint_on_athrho_works() -> None:
    """The dispersion-style parameters are addressable too."""

    result = _fit(["/athrho = 0"])
    assert _by_name(result)["/athrho"] == pytest.approx(0.0, abs=1e-8)
    assert _by_name(result)["/lnsigma"] != pytest.approx(0.0, abs=1e-6)


def test_two_constraints_work() -> None:
    result = _fit(["y:z2 = 1", "treat:z1 = 0.5"])
    values = _by_name(result)
    assert values["y:z2"] == pytest.approx(1.0, abs=1e-8)
    assert values["treat:z1"] == pytest.approx(0.5, abs=1e-8)
    assert np.isfinite(result.e["ll"])


def test_an_unknown_parameter_name_is_rejected() -> None:
    with pytest.raises(KeyError):
        _fit(["nonsense = 1"])


def test_constraints_are_refused_under_the_control_function_method() -> None:
    """The two-step procedure has no joint likelihood to restrict."""

    with pytest.raises(ConsistencyError, match="method='ml'"):
        _fit(["y:z2 = 1"], method="control")
