"""`level(#)` across the discrete/count family and `newey` -- the audit's §2 cross-family gap.

The audit recorded that only `Regress`, `RegressHighDimFixedEffects`, `Areg`, `IV2SLS/LIML` and
`margins` honoured `level(#)`; every ML estimator rejected it outright with

    TypeError: <Base>.fit() got an unexpected keyword argument 'level'

`StataResults` already carried `level` and `conf_int()` already honoured it, so the fix was a
pass-through in the shared base rather than new statistics.

Every reference value below was captured from a live Stata run on `auto.dta`.
"""

import pathlib
import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA = r"docs\data\auto.csv"

# Stata `logit foreign price mpg`, mpg row, at three levels.
STATA_LOGIT_MPG = {
    0.95: (0.1022338, 0.3654368),
    0.99: (0.0608816, 0.4067889),
    0.90: (0.1233918, 0.3442787),
}

# Stata `newey price mpg weight, lag(1)`, mpg and weight rows.
STATA_NEWEY = {
    0.95: {"mpg": (-225.1964, 126.172), "weight": (0.1350105, 3.358108)},
    0.99: {"mpg": (-282.7245, 183.7001), "weight": (-0.3926938, 3.885812)},
    0.90: {"mpg": (-196.3545, 97.33007), "weight": (0.3995768, 3.093542)},
}


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    if not pathlib.Path(DATA).exists():
        pytest.skip("auto.csv is not available")
    return pd.read_csv(DATA)


# ---------------------------------------------------------------- discrete family
@pytest.mark.parametrize("level", [0.95, 0.99, 0.90])
def test_logit_level_matches_stata(frame, level) -> None:
    fitted = ws.Logit.from_formula("foreign ~ price + mpg", frame).fit(level=level)
    low, high = (float(v) for v in fitted.conf_int().loc["mpg"])
    expected_low, expected_high = STATA_LOGIT_MPG[level]
    assert low == pytest.approx(expected_low, abs=1e-6)
    assert high == pytest.approx(expected_high, abs=1e-6)


def test_level_is_accepted_across_the_family(frame) -> None:
    """The gap was that these raised TypeError; the point is that they now take the argument."""

    builders = [
        ("Logit", "foreign ~ price + mpg"),
        ("Probit", "foreign ~ price + mpg"),
        ("Poisson", "mpg ~ price"),
    ]
    for name, formula in builders:
        estimator = getattr(ws, name, None)
        if estimator is None:
            continue
        fitted = estimator.from_formula(formula, frame).fit(level=0.99)
        assert fitted.level == pytest.approx(0.99)


def test_level_only_widens_the_interval(frame) -> None:
    """Point estimates and standard errors must not move; only the reported bounds."""

    default = ws.Logit.from_formula("foreign ~ price + mpg", frame).fit()
    wide = ws.Logit.from_formula("foreign ~ price + mpg", frame).fit(level=0.99)

    np.testing.assert_allclose(
        np.asarray(default.params, dtype=float),
        np.asarray(wide.params, dtype=float),
        rtol=1e-12,
    )
    np.testing.assert_allclose(
        np.asarray(default.cov_params(), dtype=float),
        np.asarray(wide.cov_params(), dtype=float),
        rtol=1e-12,
    )
    assert (wide.conf_int().iloc[:, 0] <= default.conf_int().iloc[:, 0] + 1e-12).all()
    assert (wide.conf_int().iloc[:, 1] >= default.conf_int().iloc[:, 1] - 1e-12).all()


def test_the_default_is_still_ninety_five_percent(frame) -> None:
    fitted = ws.Logit.from_formula("foreign ~ price + mpg", frame).fit()
    assert fitted.level == pytest.approx(0.95)
    low, high = (float(v) for v in fitted.conf_int().loc["mpg"])
    assert low == pytest.approx(STATA_LOGIT_MPG[0.95][0], abs=1e-6)


def test_level_is_a_fraction_not_a_percentage(frame) -> None:
    """R3.3: the house convention is 0.99 where Stata writes level(99)."""

    fitted = ws.Logit.from_formula("foreign ~ price + mpg", frame).fit(level=0.99)
    assert fitted.level == pytest.approx(0.99)
    narrow = ws.Logit.from_formula("foreign ~ price + mpg", frame).fit(level=0.995)
    assert narrow.level == pytest.approx(0.995)


# ---------------------------------------------------------------- newey
@pytest.mark.parametrize("level", [0.95, 0.99, 0.90])
def test_newey_level_matches_stata(frame, level) -> None:
    fitted = ws.Newey.from_formula("price ~ mpg + weight", frame, lag=1).fit(level=level)
    bounds = fitted.conf_int()
    for row, (expected_low, expected_high) in STATA_NEWEY[level].items():
        low, high = (float(v) for v in bounds.loc[row])
        # Stata prints these bounds to 6 significant figures, so 1e-4 is the finest honest
        # tolerance; a tighter one compares against its rounding, not its value.
        assert low == pytest.approx(expected_low, abs=1e-4)
        assert high == pytest.approx(expected_high, abs=1e-4)


def test_newey_point_estimates_are_unaffected_by_level(frame) -> None:
    default = ws.Newey.from_formula("price ~ mpg + weight", frame, lag=1).fit()
    wide = ws.Newey.from_formula("price ~ mpg + weight", frame, lag=1).fit(level=0.99)
    np.testing.assert_allclose(
        np.asarray(default.params, dtype=float),
        np.asarray(wide.params, dtype=float),
        rtol=1e-12,
    )


def test_newey_estimates_match_stata(frame) -> None:
    """A spot check that the level work did not disturb the estimator itself."""

    fitted = ws.Newey.from_formula("price ~ mpg + weight", frame, lag=1).fit()
    values = np.asarray(fitted.params, dtype=float)
    names = list(fitted.param_names)
    assert values[names.index("mpg")] == pytest.approx(-49.51222, abs=1e-4)
    assert values[names.index("weight")] == pytest.approx(1.746559, abs=1e-5)
    errors = np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))
    assert errors[names.index("mpg")] == pytest.approx(88.10892, abs=1e-4)
