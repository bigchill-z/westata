"""``zip ..., irr``: transform the COUNT equation to incidence-rate ratios, leave the rest alone.

``zip.sthlp`` states the scope explicitly: "Estimates are transformed only in the first equation to
incidence-rate ratios." MEASURED on StataNow 19.5 (400 rows), ``zip y x1 x2, inflate(x1) irr``::

                 IRR        std. err.
    x1      1.603233       .0897913
    x2      .7428319       .0465992
    _cons   1.346611       .1059513
    inflate:x1    .0929906      .153917      <- RAW coefficient, not exponentiated
    inflate:_cons -.5261217      .1833495     <- RAW

TWO THINGS THE MEASUREMENT SETTLED:

* ``e(b)`` is UNCHANGED by ``irr`` -- only the printed table is transformed. So this package records the
  transformed view separately (``irr_b``/``irr_se``/``irr_ci``) and leaves ``params`` alone;
  overwriting ``params`` would misreport the model to every later command.
* the transformation is CONFINED to the count block. That is the assertion with teeth: applying
  ``exp()`` to the inflation block as well would still look like a plausible table.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, keyed by this package's parameter names.
STATA_IRR = {
    "x1": 1.603233,
    "x2": 0.7428319,
    "Intercept": 1.346611,
}
STATA_IRR_SE = {"x1": 0.0897913, "x2": 0.0465992, "Intercept": 0.1059513}
#: The inflation block keeps raw coefficients under `irr`.
STATA_INFLATE_RAW = {"inflate:x1": 0.0929906, "inflate:Intercept": -0.5261217}


def _frame(seed: int = 5501) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 400
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    mean = np.exp(0.3 + 0.5 * x1 - 0.3 * x2)
    probability = 1.0 / (1.0 + np.exp(-(-0.5 + 0.4 * x1)))
    y = np.where(
        rng.uniform(size=n) < probability, 0, rng.poisson(mean)
    ).astype(float)
    return pd.DataFrame({"y": y, "x1": x1, "x2": x2})


@pytest.fixture(scope="module")
def irr_result():
    return ws.ZeroInflatedPoisson.from_formula(
        "y ~ x1 + x2", _frame(), inflate="x1"
    ).fit(irr=True)


def _lookup(result, attribute: str) -> dict[str, float]:
    names = [str(name) for name in result.param_names]
    values = np.asarray(getattr(result, attribute), dtype=float)
    return dict(zip(names, values))


def test_the_count_equation_is_exponentiated(irr_result) -> None:
    by_name = _lookup(irr_result, "irr_b")
    for name, expected in STATA_IRR.items():
        assert by_name[name] == pytest.approx(expected, rel=1e-5)


def test_the_standard_errors_use_the_delta_method(irr_result) -> None:
    by_name = _lookup(irr_result, "irr_se")
    for name, expected in STATA_IRR_SE.items():
        assert by_name[name] == pytest.approx(expected, rel=1e-5)


def test_the_inflation_equation_keeps_raw_coefficients(irr_result) -> None:
    """THE ASSERTION WITH TEETH: exponentiation must not reach the inflation block.

    Exponentiating everything would produce a plausible-looking table too, so a test that only checks
    the count rows would not catch it.
    """

    by_name = _lookup(irr_result, "irr_b")
    for name, expected in STATA_INFLATE_RAW.items():
        assert by_name[name] == pytest.approx(expected, rel=1e-5)


def test_the_parameters_themselves_are_unchanged() -> None:
    """`e(b)` is untouched by `irr` (measured), so `params` must not be rewritten."""

    frame = _frame()
    model = ws.ZeroInflatedPoisson.from_formula("y ~ x1 + x2", frame, inflate="x1")
    plain = model.fit()
    with_irr = model.fit(irr=True)
    np.testing.assert_allclose(
        np.asarray(plain.params, dtype=float),
        np.asarray(with_irr.params, dtype=float),
        rtol=1e-14,
    )


def test_irr_actually_changes_the_reported_view() -> None:
    """A guard: if `irr` were parsed and dropped the transformed view would equal the raw one."""

    frame = _frame()
    result = ws.ZeroInflatedPoisson.from_formula(
        "y ~ x1 + x2", frame, inflate="x1"
    ).fit(irr=True)
    by_name = _lookup(result, "irr_b")
    raw = dict(
        zip(
            (str(n) for n in result.param_names),
            np.asarray(result.params, dtype=float),
        )
    )
    assert abs(by_name["x1"] - raw["x1"]) > 1e-3


def test_the_interval_is_on_the_log_scale(irr_result) -> None:
    """Stata prints `exp(b +/- z*se)`, which is not `exp(b) +/- z*exp(se)`."""

    lower, upper = irr_result.irr_ci
    names = [str(name) for name in irr_result.param_names]
    position = names.index("x1")
    raw = np.asarray(irr_result.params, dtype=float)
    se = np.sqrt(np.diag(np.asarray(irr_result.cov_params(), dtype=float)))
    from scipy.stats import norm

    expected_lower = float(np.exp(raw[position] - norm.ppf(0.975) * se[position]))
    expected_upper = float(np.exp(raw[position] + norm.ppf(0.975) * se[position]))
    assert float(lower[position]) == pytest.approx(expected_lower, rel=1e-12)
    assert float(upper[position]) == pytest.approx(expected_upper, rel=1e-12)


def test_zinb_honours_irr_too() -> None:
    """The transform lives on the shared base class, so `zinb` must behave the same."""

    result = ws.ZeroInflatedNegativeBinomial.from_formula(
        "y ~ x1 + x2", _frame(), inflate="x1"
    ).fit(irr=True)
    by_name = _lookup(result, "irr_b")
    assert by_name["x1"] > 0.0
    assert by_name["inflate:x1"] < 1.0  # a raw coefficient, not a ratio
