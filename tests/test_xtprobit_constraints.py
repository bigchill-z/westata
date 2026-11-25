"""``xtprobit``: ``constraints()`` on the random-effects path, and its refusal on the pa path.

Audit 6.3 listed `constraints()` as missing. Both halves of Stata's behaviour are reproduced now.

MEASURED on StataNow 19.5 (40 x 8 panel):

    xtprobit y x, re                          b .3804898   se .0790906
    constraint define 1 [y]x = 0.5
    xtprobit y x, re constraints(1)           x = .5 (constrained)
                                              _cons .1546938
                                              e(ll) -208.18683

    xtprobit y x, pa constraints(2)           option constraints() not allowed     r(198)

Ours: x pinned at .5, _cons .1546936, e(ll) -208.1868.

THE PA REFUSAL IS STATS'S, NOT A GAP. The population-averaged estimator solves estimating equations rather than
maximising a likelihood, so there is no objective to restrict. Accepting the option there and returning an
unconstrained fit would be the silent kind of wrong -- the failure mode this project has recorded repeatedly.

THE MECHANISM IS THE SHARED NULL-SPACE SCHEME. `nl`, `frontier` and `etregress` all constrain by reparameterising
``theta = offset + B z`` with ``B`` the null space of the constraint matrix, then optimising the free ``z``.

WHY NOT A PENALTY, stated because it is the obvious alternative: adding ``lambda (R theta - r)^2`` changes the
OBJECTIVE, and the reported standard errors are the inverse Hessian of that objective. A penalty would therefore
produce correct-looking coefficients with wrong errors. The null-space form optimises the true likelihood on the
constrained manifold, so the covariance stays the likelihood's own.

THE AUXILIARY PARAMETER IS PADDED, NOT PINNED: the constraint matrix gets a zero column for ``/lnsig2u``, because
a constraint on a slope must not implicitly fix the variance. Without the padding the matrix width would not match
the parameter vector and the shape check would fire.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {
    "unconstrained": (0.3804898, 0.0790906),
    "constrained_x": 0.5,
    "constrained_cons": 0.1546938,
    "constrained_ll": -208.18683,
}


def _frame(seed: int = 4401, units: int = 40, periods: int = 8) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    effects = rng.normal(size=units) * 0.5
    rows = []
    for unit in range(units):
        for period in range(1, periods + 1):
            x = rng.normal()
            probability = 1.0 / (1.0 + np.exp(-(0.3 + 0.7 * x + effects[unit])))
            rows.append((unit + 1, period, x, float(rng.random() < probability)))
    return pd.DataFrame(rows, columns=["id", "t", "x", "y"])


def _fit(**kwargs):
    return ws.PanelProbit.from_formula("y ~ x", _frame(), entity="id", time="t").fit(**kwargs)


def _by_name(fitted) -> dict:
    return dict(zip([str(name) for name in fitted.param_names], np.asarray(fitted.params, dtype=float)))


def test_the_unconstrained_fit_matches_stata() -> None:
    """The fixture guard: the constraint comparison below is only meaningful against the right baseline."""

    params = _by_name(_fit())
    assert float(params["x"]) == pytest.approx(STATA["unconstrained"][0], abs=1e-6)


def test_constraints_are_accepted_on_the_random_effects_path() -> None:
    """THE FEATURE: `constraints` was not a parameter on `PanelProbit.fit`."""

    assert _fit(constraints=["x = 0.5"]) is not None


def test_the_constrained_slope_is_pinned_exactly() -> None:
    """A constraint must hold to machine precision, not approximately -- the null-space form makes it exact by
    construction, whereas a penalty would leave it at 0.5000001 or worse."""

    params = _by_name(_fit(constraints=["x = 0.5"]))
    assert float(params["x"]) == pytest.approx(STATA["constrained_x"], abs=1e-12)


def test_the_remaining_parameters_match_stata() -> None:
    params = _by_name(_fit(constraints=["x = 0.5"]))
    assert float(params["_cons"]) == pytest.approx(STATA["constrained_cons"], abs=1e-6)


def test_the_constrained_loglikelihood_matches_stata() -> None:
    """The sharpest check: it confirms the constraint was imposed INSIDE the likelihood rather than after the
    fact. -208.18683 is worse than the unconstrained value, as a restriction must be."""

    fitted = _fit(constraints=["x = 0.5"])
    assert float((getattr(fitted, "e", {}) or {})["ll"]) == pytest.approx(
        STATA["constrained_ll"], abs=1e-4
    )


def test_the_constraint_does_not_add_a_parameter() -> None:
    """The constrained slope is not estimated, so the count is unchanged."""

    assert len(list(_fit(constraints=["x = 0.5"]).param_names)) == len(list(_fit().param_names))


def test_the_constrained_parameter_has_zero_variance() -> None:
    """MEASURED: Stata prints `x .5 (constrained)` with NO standard error at all. A fixed parameter has no
    sampling variance, so the reported one must be exactly zero rather than the covariance of something nobody
    estimated.

    THE UNCONSTRAINED BLOCK IS NOT PROJECTED. The first version pushed the whole covariance through the null
    space, which rotated directions that were never constrained and gave _cons an SE of 13.75. Clearing the
    restricted rows and columns leaves everything else untouched, which is the contract `nl` follows.
    """

    fitted = _fit(constraints=["x = 0.5"])
    names = [str(name) for name in fitted.param_names]
    errors = np.asarray(fitted.bse, dtype=float)
    assert float(errors[names.index("x")]) == pytest.approx(0.0, abs=1e-12)


def test_the_unconstrained_parameter_keeps_a_finite_standard_error() -> None:
    """The guard for the projection bug above: _cons must still have a usable standard error."""

    fitted = _fit(constraints=["x = 0.5"])
    names = [str(name) for name in fitted.param_names]
    errors = np.asarray(fitted.bse, dtype=float)
    assert np.isfinite(float(errors[names.index("_cons")]))
    assert 0.0 < float(errors[names.index("_cons")]) < 1.0


def test_pa_refuses_constraints_as_stata_does() -> None:
    """MEASURED: `xtprobit y x, pa constraints(2)` answers r(198) "option constraints() not allowed". The
    population-averaged estimator has no likelihood to restrict."""

    with pytest.raises(Exception, match="constraints"):
        _fit(method="pa", constraints=["x = 0.5"])


def test_the_pa_refusal_names_the_reason() -> None:
    """A caller has to learn WHY, or the message reads as a missing feature."""

    with pytest.raises(Exception) as captured:
        _fit(method="pa", constraints=["x = 0.5"])
    message = str(captured.value)
    assert "r(198)" in message or "not allowed" in message
    assert "likelihood" in message or "estimating equations" in message


def test_the_pa_path_still_runs_without_constraints() -> None:
    """The refusal must be confined to the option, not the method."""

    assert _fit(method="pa") is not None
