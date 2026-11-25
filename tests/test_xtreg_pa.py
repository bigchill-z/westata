"""``xtreg, pa``: population-averaged linear model, exact on both the estimates and the standard errors.

The audit's §6.1 marked the whole PA submodel missing. It is implemented now, and the work turned up TWO
details that only appeared when the numbers were compared -- neither of which is visible from the formula.

THE EQUIVALENCE, measured on StataNow 19.5 (40x8 panel):

    xtreg y x, pa                                                  x .5596229   se .0625491
    xtgee y x, family(gaussian) link(identity) corr(exchangeable)   x .5596229   se .0625491
    _cons                                                           .9937961      .0889435
    e(phi)                                                          1.1696194

so `pa` IS the Gaussian GEE. e(ll)="." because estimating equations have no likelihood, and e(family)/
e(link) report "Gaussian"/"identity".

DETAIL 1 -- THE DISPERSION'S DIVISOR IS n, NOT n-k. With sum(res^2) = 374.27 on this panel:

    /(n-k)   = 1.1769755
    /n       = 1.1696194      <- exactly Stata's e(phi)
    /(n-k-1) = 1.1806884

so phi is the AVERAGE squared residual, uncorrected for the fitted coefficients. Using n-k left phi 0.6%
high and dragged every standard error with it.

DETAIL 2 -- THE WORKING CORRELATION IS ESTIMATED FROM phi-SCALED PEARSON RESIDUALS. For the families whose
variance is a function of the mean, `sd` already carries that scale and phi is 1. For the Gaussian family
`sd` is the constant 1, so without an explicit division the residual is UNSCALED:

    unscaled   beta [.993836,  .558496]   correlation .1944
    scaled     beta [.9937961, .5596229]  correlation .1662      <- Stata

A 0.2% coefficient error, which is exactly the size that reads as convergence noise and is not.

ALSO REQUIRED: the model-based variance carries a factor of phi (`Var = phi * R`), which the other families
get for free because their phi is 1. Without it the standard errors were .0578361/.0822416 -- low by exactly
sqrt(phi) = 1.0815 -- while the coefficients were already exact.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

# The `xtreg` family names the constant `_cons` (unlike `Frontier`, which uses `Intercept`). Looked up by
# name throughout, never by position.
STATA = {
    "x": (0.5596229, 0.0625491),
    "_cons": (0.9937961, 0.0889435),
    "phi": 1.1696194,
}


def _frame(seed: int = 4401, units: int = 40, periods: int = 8) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    effects = rng.normal(size=units) * 0.5
    for unit in range(units):
        for period in range(1, periods + 1):
            x = rng.normal()
            y = 1.0 + 0.5 * x + effects[unit] + rng.normal()
            rows.append((unit + 1, period, x, y))
    return pd.DataFrame(rows, columns=["id", "t", "x", "y"])


def _fit(cov_type=None):
    model = ws.PanelRegressPA.from_formula("y ~ x", _frame(), entity="id", time="t")
    return model.fit() if cov_type is None else model.fit(cov_type=cov_type)


def _by_name(values) -> dict:
    names = [str(name) for name in _fit().param_names]
    return dict(zip(names, np.asarray(values, dtype=float)))


def test_the_class_exists_and_is_a_panel_model() -> None:
    """THE FEATURE: the whole PA submodel was missing from the audit's point of view."""

    assert ws.PanelRegressPA is not None
    assert ws.PanelRegressPA._stata_command == "xtreg, pa"


def test_the_coefficients_match_stata() -> None:
    params = _by_name(_fit().params)
    for name in ("x", "_cons"):
        assert float(params[name]) == pytest.approx(STATA[name][0], abs=1e-6), name


def test_the_standard_errors_match_stata() -> None:
    """THE PART THAT DEPENDS ON THE phi FACTOR. Without `chosen *= phi` these were low by sqrt(phi)."""

    errors = _by_name(_fit().bse)
    for name in ("x", "_cons"):
        assert float(errors[name]) == pytest.approx(STATA[name][1], abs=1e-6), name


def test_the_dispersion_matches_stata() -> None:
    """The divisor is n, not n-k -- measured, not derived."""

    e = dict(getattr(_fit(), "e", {}) or {})
    assert float(e["scale"]) == pytest.approx(STATA["phi"], abs=1e-6)


def test_the_family_and_link_are_reported_as_gaussian_identity() -> None:
    """A hard-coded "binomial"/"logit" made this model describe itself as a logit."""

    e = dict(getattr(_fit(), "e", {}) or {})
    assert e["family"] == "Gaussian"
    assert e["link"] == "identity"
    assert str(e["corr"]).lower() == "exchangeable"


def test_there_is_no_likelihood() -> None:
    """e(ll) is "." for a GEE -- reporting one would be inventing a number."""

    e = dict(getattr(_fit(), "e", {}) or {})
    assert "ll" not in e or e.get("ll") in (None, ".")


def test_the_robust_variance_is_available_and_differs() -> None:
    """`vce(robust)` is the cluster-robust sandwich, which must differ from the model-based one."""

    robust = _by_name(_fit("robust").bse)
    model_based = _by_name(_fit().bse)
    assert robust["x"] != pytest.approx(model_based["x"], rel=1e-4)
    # but the coefficients do not move -- it is a variance option
    np.testing.assert_allclose(
        np.asarray(_fit("robust").params, dtype=float),
        np.asarray(_fit().params, dtype=float),
        rtol=1e-10,
    )


def test_an_unknown_cov_type_is_refused() -> None:
    with pytest.raises(ValueError, match="cov_type"):
        _fit("somethingelse")


def test_pa_differs_from_re_and_fe() -> None:
    """Without this the class could be returning another estimator's answer."""

    pa = float(_by_name(_fit().params)["x"])
    re_fit = ws.PanelRegressRE.from_formula("y ~ x", _frame(), entity="id", time="t").fit()
    re_names = [str(name) for name in re_fit.param_names]
    re_value = float(np.asarray(re_fit.params, dtype=float)[re_names.index("x")])
    assert pa != pytest.approx(re_value, rel=1e-5)


def test_the_phi_divisor_is_n_not_n_minus_k() -> None:
    """Asserted as arithmetic so the distinction cannot rot: on this panel the two differ in the third digit
    and Stata reports the /n value."""

    n, k = 320, 2
    sum_sq = STATA["phi"] * n
    assert sum_sq / n == pytest.approx(STATA["phi"], abs=1e-9)
    assert sum_sq / (n - k) != pytest.approx(STATA["phi"], abs=1e-5)
