"""`sureg`'s `constraints()` — implemented as a REDUCED-SYSTEM refit, which is what Stata does.

THE FINDING, established by measurement. The natural implementation -- restricted GLS on the full
6-parameter system, `beta_r = beta + (X'WX)^-1 R'[R(X'WX)^-1 R']^-1 (r - R beta)` -- reproduced the
CONSTRAINED equation exactly but left the FREE equation 2.3e-4 off Stata, two orders of magnitude worse
than this project accepts. Re-estimating Sigma from the constrained residuals did not help.

What DOES reproduce Stata is dropping the constrained regressor and refitting the whole system:

    price ~ mpg + weight  with [price]mpg = 0      ->      price ~ weight
    length ~ mpg + weight                          ->      length ~ mpg + weight

Worst beta error 1.76e-06 and worst SE error 1.79e-05, and the apparent outlier
(.0017489686 against Stata's printed .001749) lies INSIDE Stata's own printing interval.

So the reduced refit IS the estimator, not an approximation of it.

SCOPE: one coefficient set to zero, which is what Stata prints as `[price]o.mpg = 0`. Anything else
raises rather than applying a different estimator than Stata would.
"""

import pathlib
import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA = r"docs\data\auto.csv"

# Stata `sureg (price mpg weight) (length mpg weight), constraints([price]mpg = 0)`
STATA = {
    "price:weight": (2.044063, 0.3717069),
    "price:_cons": (-6.707353, 1158.45),
    "length:mpg": (-0.3980225, 0.2309938),
    "length:weight": (0.0247112, 0.001749),
    "length:_cons": (121.7946, 9.695351),
}
EQUATIONS = ["price ~ mpg + weight", "length ~ mpg + weight"]


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    if not pathlib.Path(DATA).exists():
        pytest.skip("auto.csv is not available")
    return pd.read_csv(DATA)


def _fitted(frame, constraints=None):
    model = ws.SeeminglyUnrelatedRegress.from_formula(EQUATIONS, frame)
    return model.fit(constraints=constraints) if constraints else model.fit()


def _by_name(fitted) -> dict[str, tuple[float, float]]:
    params = np.asarray(fitted.params, dtype=float)
    errors = np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))
    names = [str(name) for name in fitted.param_names]
    return {name: (float(params[i]), float(errors[i])) for i, name in enumerate(names)}


# ---------------------------------------------------------------- the constrained fit
def test_the_constrained_fit_matches_stata(frame) -> None:
    values = _by_name(_fitted(frame, ["price:mpg = 0"]))
    for name, (target_b, target_se) in STATA.items():
        assert values[name][0] == pytest.approx(target_b, rel=2e-5), name
        assert values[name][1] == pytest.approx(target_se, rel=2e-5), name


def test_the_constrained_coefficient_is_pinned_with_zero_variance(frame) -> None:
    """Stata prints `0  (omitted)`; the parameter keeps its slot so names still line up."""

    values = _by_name(_fitted(frame, ["price:mpg = 0"]))
    assert values["price:mpg"][0] == 0.0
    assert values["price:mpg"][1] == 0.0


def test_the_parameter_names_keep_their_full_shape(frame) -> None:
    """Dropping the constrained slot would shift every later name by one -- a silent, subtle break."""

    plain = [str(name) for name in _fitted(frame).param_names]
    constrained = [str(name) for name in _fitted(frame, ["price:mpg = 0"]).param_names]
    assert plain == constrained


def test_constraining_changes_the_free_equation(frame) -> None:
    """Unrestricted length:mpg is -.3554659; constrained it is -.3980225.

    If the constraint were merely recorded, the free equation would not move -- and it moving is
    precisely why the plain restricted-GLS formula (which left it 2.3e-4 off) was rejected.
    """

    plain = _by_name(_fitted(frame))["length:mpg"]
    constrained = _by_name(_fitted(frame, ["price:mpg = 0"]))["length:mpg"]
    assert plain[0] != pytest.approx(constrained[0], rel=1e-2)


def test_the_reduced_refit_equals_dropping_the_regressor(frame) -> None:
    """The estimator IS the reduced system: fitting it directly must give the same numbers."""

    constrained = _by_name(_fitted(frame, ["price:mpg = 0"]))
    direct = _by_name(
        ws.SeeminglyUnrelatedRegress.from_formula(
            ["price ~ weight", "length ~ mpg + weight"], frame
        ).fit()
    )
    for name, (target_b, target_se) in direct.items():
        assert constrained[name][0] == pytest.approx(target_b, rel=1e-9), name
        assert constrained[name][1] == pytest.approx(target_se, rel=1e-9), name


def test_the_covariance_block_for_the_constrained_parameter_is_zero(frame) -> None:
    fitted = _fitted(frame, ["price:mpg = 0"])
    covariance = np.asarray(fitted.cov_params(), dtype=float)
    names = [str(name) for name in fitted.param_names]
    position = names.index("price:mpg")
    assert np.allclose(covariance[position, :], 0.0)
    assert np.allclose(covariance[:, position], 0.0)


def test_the_unconstrained_fit_is_unchanged(frame) -> None:
    """A regression guard: adding the option must not disturb the plain path."""

    values = _by_name(_fitted(frame))
    assert values["price:mpg"][0] == pytest.approx(-49.51222, rel=1e-5)
    assert values["length:mpg"][0] == pytest.approx(-0.3554659, rel=1e-5)


# ---------------------------------------------------------------- refusals
def test_a_non_zero_restriction_is_refused(frame) -> None:
    """Only `coefficient = 0` is the reduced-system estimator; anything else needs the general form."""

    with pytest.raises(ws.ConsistencyError, match="non-zero"):
        _fitted(frame, ["price:mpg = 1.5"])


def test_a_cross_coefficient_restriction_is_refused(frame) -> None:
    with pytest.raises(ws.ConsistencyError, match="SINGLE coefficient"):
        _fitted(frame, ["price:mpg = length:mpg"])


def test_an_unknown_parameter_name_is_refused(frame) -> None:
    with pytest.raises(Exception, match="nope"):
        _fitted(frame, ["price:nope = 0"])


def test_constraining_a_constant_away_is_allowed(frame) -> None:
    """Dropping the intercept leaves the slopes; the result must stay finite."""

    values = _by_name(_fitted(frame, ["price:_cons = 0"]))
    assert np.isfinite(values["price:weight"][0])
    assert values["price:_cons"][0] == 0.0
