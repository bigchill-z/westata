"""``regress ..., beta``: standardised coefficients, printed but not stored in ``e(b)``.

``regress.sthlp`` lists ``beta`` among the reporting options. MEASURED on StataNow 19.5
(300 rows, ``regress y x1 x2, beta``)::

    y      | Coefficient  Std. err.      t    P>|t|          Beta
    x1     |   .4950385   .0889424     5.57   0.000      .2822917
    x2     |  -.3087103   .0404535    -7.63   0.000     -.3870462
    _cons  |   .9902576   .0840955    11.78   0.000             .

``e(b)`` IS BIT-IDENTICAL with and without the option -- this is a printed view, not a different fit. The
Beta column is

    beta_j = b_j * sd(x_j) / sd(y)

with ddof=1 standard deviations, and the constant prints as ``.`` because that ratio has no meaning for it.
The formula was confirmed numerically against Stata's two printed values before being implemented.

Stored as ``result.beta`` (with ``result.beta_names``) and NOT by rewriting ``params`` -- the same rule the
``irr`` views follow, since ``e(b)`` itself is unchanged.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, the printed Beta column.
STATA_BETA = {"x1": 0.2822917, "x2": -0.3870462}
#: Stata prints "." for the constant, modelled here as NaN.
CONSTANTS = ("_cons", "Intercept")


def _frame(seed: int = 6601) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 300
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n) * 2
    y = 1.0 + 0.5 * x1 - 0.3 * x2 + rng.normal(size=n) * 1.5
    return pd.DataFrame({"y": y, "x1": x1, "x2": x2})


def _by_name(result, attribute: str) -> dict[str, float]:
    names = [str(n) for n in result.param_names]
    values = np.asarray(getattr(result, attribute), dtype=float)
    return dict(zip(names, values))


@pytest.fixture(scope="module")
def beta_result():
    return ws.Regress.from_formula("y ~ x1 + x2", _frame()).fit(beta_requested=True)


def test_the_standardised_coefficients_match_stata(beta_result) -> None:
    by_name = _by_name(beta_result, "beta")
    for name, expected in STATA_BETA.items():
        assert by_name[name] == pytest.approx(expected, rel=1e-6)


def test_the_constant_has_no_standardised_coefficient(beta_result) -> None:
    """Stata prints `.` there; NaN is this package's spelling of the same absence."""

    by_name = _by_name(beta_result, "beta")
    for name in CONSTANTS:
        if name in by_name:
            assert np.isnan(by_name[name])


def test_beta_is_the_ratio_of_scaled_coefficients(beta_result) -> None:
    """THE MECHANISM: beta_j = b_j * sd(x_j) / sd(y), all with ddof=1.

    Computed here from the data rather than against another package path, so a shared mistake inside the
    estimator could not hide.
    """

    frame = _frame()
    raw = _by_name(beta_result, "params")
    transformed = _by_name(beta_result, "beta")
    sd_y = float(np.std(frame["y"].to_numpy(), ddof=1))
    for name in ("x1", "x2"):
        sd_x = float(np.std(frame[name].to_numpy(), ddof=1))
        assert transformed[name] == pytest.approx(raw[name] * sd_x / sd_y, rel=1e-12)


def test_the_parameters_are_unchanged(beta_result) -> None:
    """`e(b)` is bit-identical with and without the option, so `params` must not move."""

    plain = ws.Regress.from_formula("y ~ x1 + x2", _frame()).fit()
    np.testing.assert_allclose(
        np.asarray(plain.params, dtype=float),
        np.asarray(beta_result.params, dtype=float),
        rtol=0.0,
        atol=0.0,
    )


def test_no_beta_view_without_the_option() -> None:
    """A guard: `beta_requested` must gate the attribute, not simply always compute it."""

    assert not hasattr(ws.Regress.from_formula("y ~ x1 + x2", _frame()).fit(), "beta")


def test_the_standardised_coefficient_differs_from_the_raw_one(beta_result) -> None:
    raw = _by_name(beta_result, "params")
    transformed = _by_name(beta_result, "beta")
    for name in STATA_BETA:
        assert transformed[name] != pytest.approx(raw[name], rel=1e-6)
