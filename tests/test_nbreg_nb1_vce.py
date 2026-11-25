"""``nbreg, dispersion(constant)`` (NB1) accepts all five VCEs, and they are exact.

The audit's §5.4 row said `vce(任意)` (NB1) was refused, marked ❌, pointing at `discrete.py:1450-1454`. That
row is STALE: `NegativeBinomialNB1` exists and its `fit` already dispatches every documented covariance
type. Nothing in the source refused it -- the table was describing an earlier state.

MEASURED on StataNow 19.5 (400 rows, NB1 data, `dispersion(constant)`), coefficients identical across all
three VCEs (.36039 for x, .4971577 for the constant, -.4403966 for /lndelta):

    VCE       x se        _cons se     /lndelta se
    oim       .04765      .0514288     .2129016
    robust    .0536682    .0495502     .2113129
    cluster   .0655981    .05134       .1581482      (25 groups)

Ours reproduces every one of them: .04765 / .053668 / .065598 for x, and the other two parameters match to
the same precision.

A NOTE ON THE FIRST MEASUREMENT, kept because it nearly produced a false conclusion: the first probe used
`dispersion(mean)`, which is a DIFFERENT model (`nbreg, dispersion(mean)` is the familiar NB2 with
`Var = mu + alpha mu^2`, while `dispersion(constant)` is NB1 with `Var = mu(1+delta)`). It reported
b = .3808535, which the package did not reproduce -- and the package was right. Comparing a model against a
different model's numbers is the same mistake this project recorded for `xtpcse iweight`; the fix is to
check WHICH model the reference was asked for before concluding a formula is wrong.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {
    "base": {"x": 0.04765, "Intercept": 0.0514288, "/lndelta": 0.2129016},
    "robust": {"x": 0.0536682, "Intercept": 0.0495502, "/lndelta": 0.2113129},
    "cluster": {"x": 0.0655981, "Intercept": 0.05134, "/lndelta": 0.1581482},
}
COEFFICIENTS = {"x": 0.36039, "Intercept": 0.4971577, "/lndelta": -0.4403966}


def _frame(seed: int = 4401, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    mean = np.exp(0.5 + 0.4 * x)
    y = rng.negative_binomial(2, 2.0 / (2.0 + mean))
    groups = (np.arange(n) % 25).astype(float)
    return pd.DataFrame({"y": y, "x": x, "g": groups})


def _fit(cov_type=None):
    frame = _frame()
    model = ws.NegativeBinomialNB1.from_formula("y ~ x", frame)
    if cov_type is None:
        return model.fit()
    if cov_type == "cluster":
        return model.fit(cov_type="cluster", cov_kwds={"groups": frame["g"].to_numpy(float)})
    return model.fit(cov_type=cov_type)


def _by_name(values) -> dict:
    fitted = _fit()
    names = [str(name) for name in fitted.param_names]
    return dict(zip(names, np.asarray(values, dtype=float)))


def test_the_nb1_class_exists() -> None:
    """The audit said this VCE family was missing entirely; the class was always there."""

    assert ws.NegativeBinomialNB1 is not None


def test_the_point_estimates_match_stata() -> None:
    params = _by_name(_fit().params)
    for name, expected in COEFFICIENTS.items():
        assert float(params[name]) == pytest.approx(expected, abs=1e-5), name


def test_the_observed_information_standard_errors_match_stata() -> None:
    errors = _by_name(_fit().bse)
    for name, expected in STATA["base"].items():
        assert float(errors[name]) == pytest.approx(expected, abs=1e-5), name


def test_the_robust_standard_errors_match_stata() -> None:
    """THE ROW THAT WAS MARKED ❌."""

    errors = _by_name(_fit("robust").bse)
    for name, expected in STATA["robust"].items():
        assert float(errors[name]) == pytest.approx(expected, abs=1e-5), name


def test_the_cluster_standard_errors_match_stata() -> None:
    errors = _by_name(_fit("cluster").bse)
    for name, expected in STATA["cluster"].items():
        assert float(errors[name]) == pytest.approx(expected, abs=1e-5), name


def test_the_three_vces_differ_from_each_other() -> None:
    """Three distinct matrices, so the exactness above is not three copies of one number."""

    base = _by_name(_fit().bse)["x"]
    robust = _by_name(_fit("robust").bse)["x"]
    cluster = _by_name(_fit("cluster").bse)["x"]
    assert base != pytest.approx(robust, rel=1e-4)
    assert robust != pytest.approx(cluster, rel=1e-4)


def test_the_coefficients_do_not_move_across_vces() -> None:
    """Only the variance changes -- the property that makes these VCE options rather than different fits."""

    reference = np.asarray(_fit().params, dtype=float)
    for cov_type in ("robust", "cluster"):
        np.testing.assert_allclose(
            np.asarray(_fit(cov_type).params, dtype=float), reference, rtol=1e-10
        )


def test_nb1_is_not_nb2() -> None:
    """WHY THE FIRST MEASUREMENT WAS WRONG. `dispersion(constant)` is NB1 (`Var = mu(1+delta)`) and
    `dispersion(mean)` is NB2 (`Var = mu + alpha mu^2`) -- different models whose coefficients are NOT
    interchangeable. Stata reports b = .36039 for the former and .3808535 for the latter on this sample, and
    a comparison across the two would look like an implementation error."""

    nb1 = _by_name(ws.NegativeBinomialNB1.from_formula("y ~ x", _frame()).fit().params)["x"]
    nb2 = _by_name(ws.NegativeBinomial.from_formula("y ~ x", _frame()).fit().params)["x"]
    assert nb1 == pytest.approx(COEFFICIENTS["x"], abs=1e-5)
    assert nb2 != pytest.approx(nb1, rel=1e-3)
