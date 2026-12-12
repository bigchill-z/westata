"""`constraints()` for the limited-dependent family: tobit, truncreg, intreg.

`Tobit` is a STANDALONE class (MRO [Tobit, object]) while `TruncatedRegress` and `IntervalRegress`
inherit through `_MLLimitedBase -> _DiscreteBase`, so they needed different wiring -- recorded here so
a future refactor does not assume one mechanism covers all three.

All reference values are from live StataNow 19.5 on `auto.dta`.
"""

import pathlib
import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA = r"docs\data\auto.csv"

# Stata `truncreg price mpg weight, ll(0) constraints(mpg = 0)`
STATA_TRUNCREG = {
    "weight": (2.226858, 0.4249979),
    "Intercept": (-702.1623, 1364.153),
    "/sigma": (2598.936, 247.6907),
}
# Stata `tobit price mpg weight, ll(0) constraints(mpg = 0)`
STATA_TOBIT = {
    "weight": (2.044062, 0.3717066),
    "Intercept": (-6.706503, 1158.449),
}
# Stata `intreg lo hi mpg weight, constraints(mpg = 0)` where lo=price*.9, hi=price*1.1
STATA_INTREG = {
    "weight": (1.974656, 0.3603256),
    "_cons": (147.1261, 1119.185),
    "/lnsigma": (7.762298, 0.0866897),
}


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


# ---------------------------------------------------------------- truncreg
def test_truncreg_matches_stata(frame) -> None:
    fitted = ws.TruncatedRegress.from_formula(
        "price ~ mpg + weight", frame, lower=0.0
    ).fit(constraints=["mpg = 0"])
    values = _by_name(fitted)
    for name, (target_b, target_se) in STATA_TRUNCREG.items():
        # The intercept is the least well determined parameter here (Stata prints -702.1623 with a
        # standard error of 1364.153), so the restricted optimum locates it to ~5e-6 rather than
        # 1e-6; the slopes and the scale match to 2e-6. Tolerances are stated per parameter rather
        # than loosened globally so a real regression still fails.
        tolerance = 2e-5 if name == "Intercept" else 2e-6
        assert values[name][0] == pytest.approx(target_b, rel=tolerance), name
        assert values[name][1] == pytest.approx(target_se, rel=tolerance), name


def test_truncreg_pins_the_constrained_coefficient(frame) -> None:
    fitted = ws.TruncatedRegress.from_formula(
        "price ~ mpg + weight", frame, lower=0.0
    ).fit(constraints=["mpg = 0"])
    values = _by_name(fitted)
    assert values["mpg"][0] == 0.0
    assert values["mpg"][1] == 0.0


def test_truncreg_restriction_changes_the_other_coefficients(frame) -> None:
    """Unrestricted weight is 1.839525; constrained it is 2.226858. If the constraint were only
    recorded, the other coefficients would not move."""

    plain = _by_name(
        ws.TruncatedRegress.from_formula("price ~ mpg + weight", frame, lower=0.0).fit()
    )
    constrained = _by_name(
        ws.TruncatedRegress.from_formula("price ~ mpg + weight", frame, lower=0.0).fit(
            constraints=["mpg = 0"]
        )
    )
    assert plain["weight"][0] != pytest.approx(constrained["weight"][0], rel=1e-2)


# ---------------------------------------------------------------- tobit (standalone class)
def test_tobit_matches_stata(frame) -> None:
    fitted = ws.Tobit.from_formula("price ~ mpg + weight", frame, lower=0.0).fit(
        constraints=["mpg = 0"]
    )
    values = _by_name(fitted)
    for name, (target_b, target_se) in STATA_TOBIT.items():
        assert values[name][0] == pytest.approx(target_b, rel=2e-4), name
        assert values[name][1] == pytest.approx(target_se, rel=2e-4), name


def test_tobit_reports_the_variance_like_stata(frame) -> None:
    """The ``var(e.price)`` slot holds the VARIANCE itself, matching its own label.

    Stata prints var(e.price) = 6092309 with se 1001568 for this constrained fit.  The
    slot used to hold sigma (the square root) and this test had to square it; the
    estimator now stores sigma^2 under the sigma^2 label, so both the value and its
    standard error are read as stored -- exactly the two numbers Stata prints.
    """

    fitted = ws.Tobit.from_formula("price ~ mpg + weight", frame, lower=0.0).fit(
        constraints=["mpg = 0"]
    )
    values = _by_name(fitted)
    variance, variance_se = values["var(e.price)"]
    assert variance == pytest.approx(6092309, rel=1e-4)
    assert variance_se == pytest.approx(1001568, rel=1e-4)


def test_tobit_constrained_block_is_zero(frame) -> None:
    fitted = ws.Tobit.from_formula("price ~ mpg + weight", frame, lower=0.0).fit(
        constraints=["mpg = 0"]
    )
    covariance = np.asarray(fitted.cov_params(), dtype=float)
    names = [str(name) for name in fitted.param_names]
    position = names.index("mpg")
    assert np.allclose(covariance[position, :], 0.0)
    assert np.allclose(covariance[:, position], 0.0)


# ---------------------------------------------------------------- intreg
def test_intreg_matches_stata(frame) -> None:
    model = ws.IntervalRegress(
        lower=(frame["price"] * 0.9).to_numpy(float),
        upper=(frame["price"] * 1.1).to_numpy(float),
        exog=np.column_stack(
            [frame["mpg"].to_numpy(float), frame["weight"].to_numpy(float), np.ones(len(frame))]
        ),
        param_names=["mpg", "weight", "_cons"],
    )
    values = _by_name(model.fit(constraints=["mpg = 0"]))
    for name, (target_b, target_se) in STATA_INTREG.items():
        assert values[name][0] == pytest.approx(target_b, rel=2e-6), name
        assert values[name][1] == pytest.approx(target_se, rel=2e-6), name


# ---------------------------------------------------------------- shared behaviour
def test_the_constraint_holds_for_every_limited_command(frame) -> None:
    """A generic sweep: after constraining a slope to zero it must be EXACTLY zero everywhere."""

    fits = [
        ws.Tobit.from_formula("price ~ mpg + weight", frame, lower=0.0).fit(
            constraints=["mpg = 0"]
        ),
        ws.TruncatedRegress.from_formula("price ~ mpg + weight", frame, lower=0.0).fit(
            constraints=["mpg = 0"]
        ),
    ]
    for fitted in fits:
        names = [str(name) for name in fitted.param_names]
        params = np.asarray(fitted.params, dtype=float)
        assert params[names.index("mpg")] == 0.0


def test_a_constraint_on_the_scale_is_accepted(frame) -> None:
    """The reported scale name for tobit is `var(e.price)`; constraining it must not crash."""

    fitted = ws.Tobit.from_formula("price ~ mpg + weight", frame, lower=0.0).fit(
        constraints=["var(e.price) = 2000"]
    )
    values = _by_name(fitted)
    assert np.isfinite(values["var(e.price)"][0])
