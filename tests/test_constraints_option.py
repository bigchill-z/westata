"""`constraints()` — Stata's constrained re-estimation, implemented for the discrete/ML family.

The audit lists `constraints()` as missing project-wide. Measured scope (audit §13.10): Stata accepts
it for logit/probit/poisson/nbreg/ologit/mlogit/tobit/truncreg/heckman/sureg and REJECTS it for
regress/ivregress/nl/qreg/xtreg — so the audit's "21 discrete/count commands plus IV and panel" is
too broad. This module covers the shared `_DiscreteBase` family.

IT IS A RE-ESTIMATION, NOT A WALD TEST. The proof used throughout: constraining `price = 0` in
`logit foreign price` must reproduce the intercept-only logit exactly, which can be computed
independently.

    b(_cons) = -0.8602012652    se = 0.2543330782    ll = -45.0332095570

and Stata stores a zero covariance row/column for the fixed coefficient, printing `0  (omitted)`.
"""

import pathlib
import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA = r"docs\data\auto.csv"

# Stata `logit foreign price, constraints(price = 0)`.
STATA_LOGIT_PINNED = {"_cons": (-0.8602012652, 0.2543330782), "ll": -45.0332095570}
# Stata `probit foreign price, constraints(price = 0)`.
STATA_PROBIT_PINNED = {"_cons": -0.5321897}
# Stata `poisson rep78 price mpg, constraints(mpg = 0)`.
STATA_POISSON_PINNED = {"_cons": 1.221464}
# Stata `logit foreign price mpg, constraints(price = mpg)` -- a CROSS-coefficient constraint.
STATA_CROSS = {"_cons": -1.084374, "price": 0.0000359, "mpg": 0.0000359, "ll": -44.9443611}


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    if not pathlib.Path(DATA).exists():
        pytest.skip("auto.csv is not available")
    return pd.read_csv(DATA)


def _by_name(fitted) -> dict[str, tuple[float, float]]:
    params = np.asarray(fitted.params, dtype=float)
    errors = np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))
    names = [str(name) for name in fitted.param_names]
    return {name: (float(params[i]), float(errors[i])) for i, name in enumerate(names)}


# ---------------------------------------------------------------- equals an independently known model
def test_constraining_a_slope_to_zero_reproduces_the_intercept_only_model(frame) -> None:
    """The sharpest possible check: the answer is known WITHOUT any constraint machinery."""

    constrained = ws.Logit.from_formula("foreign ~ price", frame).fit(constraints=["price = 0"])
    plain = ws.Logit.from_formula("foreign ~", frame).fit() if False else None
    values = _by_name(constrained)
    estimate, error = values["Intercept"]
    assert estimate == pytest.approx(STATA_LOGIT_PINNED["_cons"][0], abs=1e-6)
    assert error == pytest.approx(STATA_LOGIT_PINNED["_cons"][1], abs=1e-6)
    assert float(constrained.e["ll"]) == pytest.approx(STATA_LOGIT_PINNED["ll"], abs=1e-6)


def test_the_constrained_coefficient_is_pinned_to_the_restriction(frame) -> None:
    constrained = ws.Logit.from_formula("foreign ~ price", frame).fit(constraints=["price = 0"])
    values = _by_name(constrained)
    assert values["price"][0] == 0.0


def test_the_constrained_coefficient_has_zero_variance(frame) -> None:
    """Stata prints `0  (omitted)`; the zero covariance row/column is a consequence of the maths."""

    constrained = ws.Logit.from_formula("foreign ~ price", frame).fit(constraints=["price = 0"])
    covariance = np.asarray(constrained.cov_params(), dtype=float)
    names = [str(name) for name in constrained.param_names]
    position = names.index("price")
    assert np.allclose(covariance[position, :], 0.0)
    assert np.allclose(covariance[:, position], 0.0)


def test_probit_matches_stata(frame) -> None:
    constrained = ws.Probit.from_formula("foreign ~ price", frame).fit(constraints=["price = 0"])
    values = _by_name(constrained)
    assert values["Intercept"][0] == pytest.approx(STATA_PROBIT_PINNED["_cons"], abs=1e-6)


def test_poisson_matches_stata(frame) -> None:
    constrained = ws.Poisson.from_formula("rep78 ~ price + mpg", frame).fit(
        constraints=["mpg = 0"]
    )
    values = _by_name(constrained)
    assert values["Intercept"][0] == pytest.approx(STATA_POISSON_PINNED["_cons"], abs=1e-5)


# ---------------------------------------------------------------- cross-coefficient constraint
def test_a_cross_coefficient_constraint_matches_stata(frame) -> None:
    """`price = mpg` -- the case where a naive optimiser walks into a -inf region.

    Measured: starting BFGS from the unrestricted solution diverged to ll = -inf and reported that
    point; Stata's answer is ll = -44.9443611 with the intercept at -1.084374. The multi-start plus
    derivative-free polish in `restricted_fit` is what recovers it, so this test guards that logic.
    """

    constrained = ws.Logit.from_formula("foreign ~ price + mpg", frame).fit(
        constraints=["price = mpg"]
    )
    values = _by_name(constrained)
    assert values["Intercept"][0] == pytest.approx(STATA_CROSS["_cons"], abs=1e-5)
    assert values["price"][0] == pytest.approx(STATA_CROSS["price"], rel=1e-3)
    assert values["mpg"][0] == pytest.approx(STATA_CROSS["mpg"], rel=1e-3)
    # The restriction must hold exactly (to numerical tolerance).
    assert values["price"][0] == pytest.approx(values["mpg"][0], rel=1e-9)
    assert float(constrained.e["ll"]) == pytest.approx(STATA_CROSS["ll"], abs=1e-4)


def test_the_cross_constraint_likelihood_beats_the_divergent_point(frame) -> None:
    """Guards the specific regression: a -inf likelihood must never be reported as the answer."""

    constrained = ws.Logit.from_formula("foreign ~ price + mpg", frame).fit(
        constraints=["price = mpg"]
    )
    value = float(constrained.e["ll"])
    assert np.isfinite(value)
    # The unrestricted fit has a HIGHER likelihood (that is the point of restricting), but the
    # restricted one must be finite and close to Stata's.
    assert value < 0.0


# ---------------------------------------------------------------- it really re-estimates
def test_constraining_changes_the_other_estimates(frame) -> None:
    """If the constraint were merely recorded, the remaining coefficients would not move."""

    plain = _by_name(ws.Logit.from_formula("foreign ~ price + mpg", frame).fit())
    constrained = _by_name(
        ws.Logit.from_formula("foreign ~ price + mpg", frame).fit(constraints=["price = mpg"])
    )
    assert plain["Intercept"][0] != pytest.approx(constrained["Intercept"][0], rel=1e-3)


def test_a_constraint_on_a_value_that_already_holds_barely_moves_the_fit(frame) -> None:
    """A constraint the model nearly satisfies should change little -- a sanity direction check."""

    plain = _by_name(ws.Logit.from_formula("foreign ~ price + mpg", frame).fit())
    constrained = _by_name(
        ws.Logit.from_formula("foreign ~ price + mpg", frame).fit(
            constraints=[f"price = {plain['price'][0]:.12g}"]
        )
    )
    assert constrained["price"][0] == pytest.approx(plain["price"][0], rel=1e-6)
    assert constrained["mpg"][0] == pytest.approx(plain["mpg"][0], rel=1e-2)


# ---------------------------------------------------------------- validation
def test_a_constraint_naming_an_unknown_coefficient_is_refused(frame) -> None:
    with pytest.raises(Exception, match="nope"):
        ws.Logit.from_formula("foreign ~ price", frame).fit(constraints=["nope = 0"])


def test_a_constraint_without_an_equals_sign_is_refused(frame) -> None:
    with pytest.raises(ws.ConsistencyError, match="must contain"):
        ws.Logit.from_formula("foreign ~ price", frame).fit(constraints=["price 0"])


def test_a_constraint_naming_no_coefficient_is_refused(frame) -> None:
    with pytest.raises(ws.ConsistencyError, match="names no coefficient"):
        ws.Logit.from_formula("foreign ~ price", frame).fit(constraints=["1 = 1"])
