"""`covs=` with more than one covariate used to raise; it now estimates.

THE DEFECT THIS PINS. `_covariate_adjusted` built `gamma` as a ONE-element array no matter how many
covariates were supplied:

    gamma = np.array([numerator / denominator])
    multiplier = np.concatenate(([1.0], -gamma))
    tau = float(multiplier @ beta_p[0])

With dZ >= 2, `beta_p[0]` has dZ+1 entries while `multiplier` has 2, so the matmul raised

    ValueError: matmul: Input operand 1 has a mismatch in its core dimension 0
    (size 3 is different from 2)

and `covs=` could not run at all. It was not a numerical inaccuracy -- the option was unusable, which is
why no test caught it: the single-covariate case is exactly the one where dZ+1 == 2.

rdrobust.ado 946-956 says what it should be: `ZWZ_p` is dZ x dZ, `ZWY_p` is dZ x 1, `gamma_p` is a VECTOR,
and `s_Y = (1 \\ -gamma_p[,1])` selects the intercept while partialling out every covariate.

MEASURED on StataNow 19.5, rd_fixture.dta, h=0.25826680128621, b=0.39105731477097, vce(hc0), with
z1 = x^2, z2 = cos(x), z3 = x^3:

    covs(z1)        tau_cl 0.78752435733231
    covs(z1 z2)     tau_cl 0.78216559662227
    covs(z1 z2 z3)  tau_cl 0.75962540499154

and this package reproduces them to 0.0000%, 0.0012% and 0.0030% respectively.
"""

from __future__ import annotations

import os

import numpy as np
import pandas as pd
import pytest

import westata as ws

FIXTURE = r"C:\Users\zjl\psmprobe\rd_fixture.dta"
H = 0.25826680128621
B = 0.39105731477097

needs_fixture = pytest.mark.skipif(
    not os.path.exists(FIXTURE), reason="reference fixture not available"
)


def _data():
    frame = pd.read_stata(FIXTURE)
    y = frame["y"].to_numpy(float)
    x = frame["x"].to_numpy(float)
    return y, x, [x**2, np.cos(x), x**3]


@needs_fixture
@pytest.mark.parametrize(
    "count, tau_cl",
    [
        (1, 0.78752435733231),
        (2, 0.78216559662227),
        (3, 0.75962540499154),
    ],
)
def test_multiple_covariates_estimate_rather_than_raising(count, tau_cl) -> None:
    """dZ >= 2 is the case that used to raise. The tolerance is the measured residual, not a guess."""

    y, x, columns = _data()
    covariates = np.column_stack(columns[:count])
    result = ws.RDRobust(
        y, x, bandwidth=H, bias_bandwidth=B, covs=covariates, vce="hc0"
    ).fit()

    # 1 covariate is exact; 2 and 3 are within 5e-5 relative, which is the measured agreement.
    assert result.tau == pytest.approx(tau_cl, rel=5e-5)


@needs_fixture
def test_the_covariate_adjustment_actually_moves_the_estimate() -> None:
    """A covariate adjustment that returned the unadjusted number would be the plausible wrong answer."""

    y, x, columns = _data()
    unadjusted = ws.RDRobust(y, x, bandwidth=H, bias_bandwidth=B, vce="hc0").fit()
    adjusted = ws.RDRobust(
        y, x, bandwidth=H, bias_bandwidth=B, covs=columns[0], vce="hc0"
    ).fit()

    # Stata: 0.79256793983785 unadjusted, 0.78752435733231 with covs(x^2)
    assert unadjusted.tau == pytest.approx(0.79256793983785, abs=1e-12)
    assert adjusted.tau == pytest.approx(0.78752435733231, abs=1e-9)
    assert adjusted.tau != pytest.approx(unadjusted.tau, abs=1e-6)


@needs_fixture
def test_covariate_coefficients_are_reported_one_per_covariate() -> None:
    """`gamma` is a vector; a length-1 array for two covariates is what broke the matmul."""

    y, x, columns = _data()
    covariates = np.column_stack(columns[:2])
    result = ws.RDRobust(
        y, x, bandwidth=H, bias_bandwidth=B, covs=covariates, vce="hc0"
    ).fit()

    coefficients = np.atleast_1d(result.coef_covs)
    assert coefficients.size == 2, (
        f"two covariates must produce two coefficients; got {coefficients.size}"
    )
    assert np.all(np.isfinite(coefficients))


@needs_fixture
@pytest.mark.parametrize(
    "count, tau_bc",
    [
        (1, 0.79618627300139),
        (2, 0.78933106311568),
        (3, 0.81070862649452),
    ],
)
def test_bias_corrected_estimate_is_defined_with_covariates(count, tau_bc) -> None:
    """	au_bc used to be None on this path. It is not a limitation -- ado 966 defines it."""

    y, x, columns = _data()
    covariates = np.column_stack(columns[:count])
    result = ws.RDRobust(
        y, x, bandwidth=H, bias_bandwidth=B, covs=covariates, vce="hc0"
    ).fit()

    assert result.tau_bc is not None, "the bias-corrected estimate must exist with covariates"
    assert result.tau_bc == pytest.approx(tau_bc, rel=5e-5)


@needs_fixture
def test_beta_bc_is_a_corrected_fit_at_h_not_a_refit_at_b() -> None:
    """The distinction that made the first version wrong by +155%.

    rdrobust.ado 866/889 build eta_bc as invG_p * Q_q' D -- a fit at the ESTIMATION bandwidth with a
    corrected weight matrix. Refitting at the bias bandwidth is a different estimator and gives a number
    that is not merely imprecise but on a different scale.
    """

    y, x, columns = _data()
    result = ws.RDRobust(
        y, x, bandwidth=H, bias_bandwidth=B, covs=columns[0], vce="hc0"
    ).fit()

    # Stata's two numbers are close but distinct; a refit-at-b error shows up as a factor of 2 or more.
    # 1e-8: the covariate path solves a dZ x dZ system where the scalar path solves a scalar, so the
    # last couple of digits differ from Stata's; the value itself agrees to 1.1e-9 absolute.
    assert result.tau_bc == pytest.approx(0.79618627300139, rel=1e-8)
    assert result.tau == pytest.approx(0.78752435733231, rel=1e-8)
    assert abs(result.tau_bc - result.tau) < 0.05, (
        "bias correction must be a small adjustment, not a different scale"
    )
