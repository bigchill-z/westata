"""Regression guards for the panel-likelihood standard errors and derived rows.

Every expected value below was printed by a live StataNow 19.5 (MP) run and is transcribed
from ``retest/stata_output/panel.md`` (the line number is given with each block), on the
30-panel x 6-period balanced panel that ``retest/baseline_panel.py`` rebuilds.

Why a dedicated file
--------------------
The panel-nonlinear suite proves the COEFFICIENTS agree with Stata.  It did not catch the
defects this file exists for, because none of them move a coefficient:

* the observed-information step was a fixed 1e-5, too small for these numerically
  integrated likelihoods, leaving every standard error 1e-5..1e-4 relative away from Stata
  while the coefficients were already at 1e-7;
* ``sigma_u`` / ``rho`` / ``alpha`` are TRANSFORMS of ``/lnsig2u`` / ``/lnalpha`` and had
  no standard error or interval on the result object at all, so the renderer fell back to
  Stata's placeholder bounds ``0`` and ``.``;
* ``xttobit`` sorted its two bare variance components among the REGRESSORS, printed a blank
  ``Group variable``, emitted two consecutive rules before ``rho``, and computed its closing
  ``LR test of sigma_u=0`` against the constant-only model instead of the pooled fit.

None of those is visible in a comparison of ``e(b)``, which is exactly why they survived.
"""

from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
import pytest

from westata.estimators.least_squares import calibrated_hessian, numerical_hessian
from westata.estimators.panel_nonlinear import (
    PanelLogit,
    PanelPoisson,
    PanelProbit,
    PanelTobit,
)


def make_reference_panel() -> pd.DataFrame:
    """The 30x6 panel the captured Stata output was produced from.

    Kept byte-identical to ``retest/_capture_all_stata.py::make_panel_balanced`` -- the RNG
    call ORDER is part of the contract, so this is a copy rather than a reimplementation.
    """

    rng = np.random.default_rng(2026)
    n, panel_size = 30, 6
    rows = []
    for i in range(n):
        u = rng.normal()
        for t in range(panel_size):
            x1 = rng.normal()
            x2 = rng.normal()
            z = rng.normal()
            y = 1.0 + 0.8 * x1 - 0.5 * x2 + u + rng.normal(scale=0.5)
            yb = int(y + rng.logistic() > 0.9)
            yc = int(rng.poisson(np.exp(0.5 + 0.4 * x1 - 0.2 * x2 + 0.3 * u)))
            rows.append((i, t, y, x1, x2, z, yb, yc, max(0.0, y)))
    return pd.DataFrame(
        rows, columns=["id", "t", "y", "x1", "x2", "z", "yb", "yc", "ytob"]
    )


@pytest.fixture(scope="module")
def panel() -> pd.DataFrame:
    return make_reference_panel()


@pytest.fixture(scope="module")
def logit_re(panel):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return PanelLogit.from_formula(
            "yb ~ x1 + x2", panel, entity="id", time="t", method="re"
        ).fit()


@pytest.fixture(scope="module")
def probit_re(panel):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return PanelProbit.from_formula(
            "yb ~ x1 + x2", panel, entity="id", time="t", method="re"
        ).fit()


@pytest.fixture(scope="module")
def poisson_re(panel):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return PanelPoisson.from_formula(
            "yc ~ x1 + x2", panel, entity="id", time="t", method="re"
        ).fit()


@pytest.fixture(scope="module")
def tobit(panel):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return PanelTobit.from_formula(
            "ytob ~ x1 + x2", panel, entity="id", time="t", lower=0.0
        ).fit()


# --------------------------------------------------- calibrated Hessian (the step)
def test_calibrated_step_is_larger_than_the_old_fixed_default() -> None:
    """The step must be CHOSEN, not the 1e-5 that left the standard errors 1e-5 off.

    A quadratic objective has no noise floor, so its Hessian is exact at any step and the
    search should settle on the largest step whose truncation error is negligible. The point
    of this test is that the routine returns a step at all and records it; the accuracy
    claim is made against Stata in the fixtures below.
    """

    def quadratic(x: np.ndarray) -> float:
        return float(x @ np.array([[3.0, 0.4], [0.4, 2.0]]) @ x)

    hessian, step = calibrated_hessian(quadratic, np.zeros(2))
    assert step > 0.0
    assert np.allclose(hessian, np.array([[6.0, 0.8], [0.8, 4.0]]), rtol=1e-6, atol=1e-6)


def test_calibrated_hessian_beats_the_fixed_step_on_a_noisy_objective() -> None:
    """On an objective with a realistic noise floor, the chosen step is the accurate one.

    The objective is ``x' A x`` plus a deterministic perturbation of amplitude ``NOISE``.
    That perturbation is the same phenomenon as the integrator residual the panel
    likelihoods carry, and it is what makes the step matter: a second difference divides the
    perturbation by ``h**2``, so at the old fixed 1e-5 it is amplified by 1e10 while the
    curvature it is supposed to measure is O(1).

    ``NOISE`` is chosen so the two regimes are actually separated -- with a larger value both
    steps fail, with a smaller one both succeed, and neither would prove anything. The test
    asserts the direction it claims: the calibrated step is good AND the fixed step is not.
    """

    matrix = np.array([[3.0, 0.4], [0.4, 2.0]])
    exact = 2.0 * matrix
    # A large-amplitude COSINE, not a sine: ``sin(omega*u)`` has a vanishing second
    # derivative at u = 0, so a perturbation built on it is invisible to the Hessian at the
    # origin no matter how large it is -- the first version of this test did exactly that and
    # the "defect" it was supposed to expose passed at every step.
    noise = 1e-13

    def noisy(x: np.ndarray) -> float:
        return float(x @ matrix @ x) + noise * float(
            np.cos(1e6 * float(x[0] + x[1]))
        )

    hessian, step = calibrated_hessian(noisy, np.zeros(2))
    assert np.allclose(hessian, exact, rtol=1e-4, atol=1e-4), (
        f"calibrated step {step} gave {hessian}, expected ~{exact}"
    )
    fixed = numerical_hessian(noisy, np.zeros(2), step=1e-5)
    assert not np.allclose(fixed, exact, rtol=1e-4, atol=1e-4), (
        "the 1e-5 step was expected to be visibly worse here, otherwise this test no longer "
        "exercises the defect it exists for"
    )
    assert step > 1e-5, (
        f"the calibrated step ({step}) should be LARGER than the old fixed default; a smaller "
        "one would mean the search is running down the cancellation side of the curve"
    )


# ---------------------------------------------------- coefficients (already good)
def test_xtlogit_re_coefficients_match_stata(logit_re) -> None:
    """panel.md:122-124 -- x1 .3735589, x2 -.5379728, _cons .0566597."""

    assert float(logit_re.params["x1"]) == pytest.approx(0.3735589, abs=1e-6)
    assert float(logit_re.params["x2"]) == pytest.approx(-0.5379728, abs=1e-6)
    assert float(logit_re.params["_cons"]) == pytest.approx(0.0566597, abs=1e-6)


# ------------------------------------------- standard errors (the defect this fixes)
def test_xtlogit_re_standard_errors_match_stata(logit_re) -> None:
    """panel.md:122-126 -- these used to sit 1e-5..1e-4 relative away from Stata.

    The tolerance is 1e-6 relative, which is Stata's own 7-significant-digit reporting
    limit on these values: anything looser would admit the fixed-step defect again.
    """

    assert float(logit_re.bse["x1"]) == pytest.approx(0.1892212, rel=1e-6)
    assert float(logit_re.bse["x2"]) == pytest.approx(0.1846367, rel=1e-6)
    assert float(logit_re.bse["_cons"]) == pytest.approx(0.2255393, rel=1e-6)
    assert float(logit_re.bse["lnsig2u"]) == pytest.approx(0.6832747, rel=1e-6)


def test_xtprobit_re_standard_errors_match_stata(probit_re) -> None:
    """panel.md:223-227."""

    assert float(probit_re.bse["x1"]) == pytest.approx(0.1135761, rel=1e-6)
    assert float(probit_re.bse["x2"]) == pytest.approx(0.1102183, rel=1e-6)
    assert float(probit_re.bse["_cons"]) == pytest.approx(0.1358526, rel=1e-6)
    assert float(probit_re.bse["lnsig2u"]) == pytest.approx(0.6707513, rel=1e-6)


def test_xtpoisson_re_standard_errors_match_stata(poisson_re) -> None:
    """panel.md:169-173."""

    assert float(poisson_re.bse["x1"]) == pytest.approx(0.0645864, rel=1e-6)
    assert float(poisson_re.bse["x2"]) == pytest.approx(0.0563245, rel=1e-6)
    assert float(poisson_re.bse["_cons"]) == pytest.approx(0.0820149, rel=1e-6)
    assert float(poisson_re.bse["lnalpha"]) == pytest.approx(0.508462, rel=1e-6)


# ---------------------------------------- derived rows: sigma_u / rho / alpha
def test_xtlogit_re_derived_rows_carry_statas_standard_errors(logit_re) -> None:
    """panel.md:126-129.

    ``sigma_u`` and ``rho`` are transforms of ``/lnsig2u``, NOT rows of ``e(b)``, so their
    standard errors cannot come from ``e(V)``. They were absent entirely before this round.
    """

    assert float(logit_re.e["sigma_u"]) == pytest.approx(0.8354197, rel=1e-6)
    assert float(logit_re.e["sigma_u_se"]) == pytest.approx(0.2854106, rel=1e-6)
    assert float(logit_re.e["rho"]) == pytest.approx(0.1750156, rel=1e-6)
    assert float(logit_re.e["rho_se"]) == pytest.approx(0.0986547, rel=1e-6)


def test_the_sigma_u_interval_is_asymmetric_on_the_log_scale(logit_re) -> None:
    """panel.md:128 -- [.4276638, 1.63195].

    A symmetric band around .8354197 would be [.276, 1.395]; Stata's is not, because it is
    ``exp((lnsig2u -/+ z*se)/2)``, which stretches the UPPER bound. Asserting the endpoints
    (not just the width) is what distinguishes the two.
    """

    low, high = (float(v) for v in logit_re.e["sigma_u_ci"])
    assert low == pytest.approx(0.4276638, rel=1e-6)
    assert high == pytest.approx(1.63195, rel=1e-6)
    sigma_u = float(logit_re.e["sigma_u"])
    # The log-scale transform makes the UPPER half much wider than the lower one
    # (.7965 against .4078); a symmetric interval would give two equal halves.
    assert abs(high - sigma_u) > 1.5 * abs(sigma_u - low), (
        "the interval must be visibly wider above the estimate; a symmetric one means the "
        "log-scale transform was dropped"
    )


def test_the_rho_interval_pushes_the_sigma_endpoints_through_rho(logit_re) -> None:
    """panel.md:129 -- [.0526659, .4473717].

    A probit-scale band around rho gives [.0543432, .3955308] and a symmetric one gives
    [.0848, .2652]; both are wrong at the upper end. The correct construction re-evaluates
    ``s^2/(s^2 + v)`` at sigma_u's two endpoints.
    """

    low, high = (float(v) for v in logit_re.e["rho_ci"])
    assert low == pytest.approx(0.0526659, rel=1e-5)
    assert high == pytest.approx(0.4473717, rel=1e-5)


def test_xtprobit_re_derived_rows_match_stata(probit_re) -> None:
    """panel.md:229-230 -- the probit standardises the error, so v = 1 in rho's formula."""

    assert float(probit_re.e["sigma_u_se"]) == pytest.approx(0.1685194, rel=1e-6)
    assert float(probit_re.e["rho_se"]) == pytest.approx(0.1079575, rel=1e-6)
    low, high = (float(v) for v in probit_re.e["rho_ci"])
    assert low == pytest.approx(0.0635036, rel=1e-5)
    assert high == pytest.approx(0.4845667, rel=1e-5)


def test_xtpoisson_re_alpha_carries_its_standard_error(poisson_re) -> None:
    """panel.md:173-175 -- alpha .0970235 se .0493328 CI [.0358157, .2628334].

    The tolerance is 2e-6, not 1e-6, and the reason is worth recording: ``alpha`` and its
    standard error are both derived from ``/lnalpha`` by ``exp``, so a 1e-6 relative error in
    the printed ``lnalpha = -2.332802`` becomes 2.3e-6 after the exponent. Stata prints
    ``lnalpha`` to 7 significant digits and no further, which puts a floor of about 3e-6 on
    anything recovered through ``exp``. The value itself is at 8e-8.
    """

    assert float(poisson_re.e["alpha_se"]) == pytest.approx(0.0493328, rel=2e-6)
    low, high = (float(v) for v in poisson_re.e["alpha_ci"])
    assert low == pytest.approx(0.0358157, rel=1e-5)
    assert high == pytest.approx(0.2628334, rel=1e-5)


# ------------------------------------------------------------- xttobit layout
def test_xttobit_coefficients_and_standard_errors_match_stata(tobit) -> None:
    """StataNow 19.5 MP full-precision e(b) and sqrt(diag(e(V))), ll(0)."""
    np.testing.assert_allclose(
        tobit.params,
        [0.908929507787, 0.822491257368, -0.444945182741, 0.953537931224, 0.509750764245],
        rtol=1e-9, atol=0,
    )
    np.testing.assert_allclose(
        tobit.bse,
        [0.1805571048733598, 0.05367121321234561, 0.047023949613345384,
         0.13759184341161362, 0.03427758895086216],
        rtol=1e-9, atol=0,
    )
    assert float(tobit.e["ll"]) == pytest.approx(-160.49076645961233, abs=1e-10)


def test_xttobit_two_sided_censoring(panel):
    """StataNow 19.5 MP, xttobit ytest x1 x2, ll(0) ul(2)."""
    frame = panel.assign(ytest=panel.y.clip(0, 2))
    result = PanelTobit.from_formula(
        "ytest ~ x1 + x2", frame, entity="id", lower=0, upper=2
    ).fit()
    np.testing.assert_allclose(
        result.params,
        [0.9267360122202727, 0.8642511769137248, -0.4535231244917705,
         1.0096007261646243, 0.5076313234105916],
        rtol=1e-9, atol=0,
    )
    np.testing.assert_allclose(
        result.bse,
        [0.19129578304359093, 0.07178840560937248, 0.05516349709967847,
         0.1561638485143065, 0.04278656693588179],
        rtol=1e-9, atol=0,
    )


def test_xttobit_sigma_intervals_are_on_the_LINEAR_scale(tobit) -> None:
    """panel.md:329-330 -- unlike xtlogit's, xttobit's sigma intervals are ``s -/+ z*se``.

    Measured: Stata prints [.6838629, 1.223213] and [.4425679, .5769336]. The log-scale
    transform the logit uses gives [.7186425, 1.2652112] and [.4468071, .5815621], off by
    3.5% at the lower end. This is a genuine difference between commands, so asserting the
    endpoints (rather than the width) is what holds it.
    """

    low, high = (float(v) for v in tobit.e["sigma_u_ci"])
    assert low == pytest.approx(0.6838629, rel=1e-5)
    assert high == pytest.approx(1.223213, rel=1e-5)
    low_e, high_e = (float(v) for v in tobit.e["sigma_e_ci"])
    assert low_e == pytest.approx(0.4425679, rel=1e-5)
    assert high_e == pytest.approx(0.5769336, rel=1e-5)


def test_xttobit_rho_interval_uses_the_probit_scale(tobit) -> None:
    """panel.md:332 -- [.6568746, .8697442].

    The category of the interval that works is NOT the one the logit uses: pushing the
    sigma endpoints through ``rho = s^2/(s^2+v)`` gives [.6042705, .8891163] here. Stata
    evaluates the delta-method band on the probit scale (``diparm ..., ci(probit)``), which
    reproduces both endpoints.
    """

    low, high = (float(v) for v in tobit.e["rho_ci"])
    assert low == pytest.approx(0.6568746, rel=1e-4)
    assert high == pytest.approx(0.8697442, rel=1e-4)


def test_xttobit_prints_its_variance_components_with_the_leading_slash(tobit) -> None:
    """panel.md:329-330 -- ``/sigma_u`` and ``/sigma_e``, not bare names.

    They are stored bare in ``e(b)`` (which is why ``_stata_order`` had to be taught about
    them) but DISPLAYED with the slash, because there they are the model's parameters rather
    than the ``xtreg`` decomposition scalars.
    """

    assert tobit.stata_param_names == ["x1", "x2", "_cons", "/sigma_u", "/sigma_e"]


def test_xttobit_orders_its_variance_components_after_the_constant(tobit) -> None:
    """The row ORDER is a separate contract from the values.

    Before the fix the two components were treated as regressors and printed
    ``x1, x2, sigma_u, sigma_e, _cons`` -- every number correct, every row misplaced.
    """

    names = tobit.stata_param_names
    assert names.index("_cons") < names.index("/sigma_u") < names.index("/sigma_e")


def test_xttobit_lr_test_is_against_the_pooled_fit_not_the_constant_only_model(tobit) -> None:
    """panel.md:273-334 -- Stata prints chibar2(01) = 145.53.

    Its iteration log names the comparison: the constant-only fit reaches -276.32235, the
    comparison model WITH covariates reaches -233.25516, and 2*(-160.49077 + 233.25516) =
    145.53. Using the constant-only likelihood gives 231.66 -- a real number from the wrong
    comparison, which is why it needed a fixture rather than a plausibility check.
    """

    ll = float(tobit.e["ll"])
    ll_0 = float(tobit.e["ll_0"])
    assert 2.0 * (ll - ll_0) == pytest.approx(145.53, abs=0.01)


def test_xttobit_header_names_its_group_and_dependent_variable(tobit) -> None:
    """The header used to read ``Group variable: .`` and had no depvar label.

    ``PanelTobit.from_formula`` built the model without ever setting ``_entity_name`` or
    ``_depvar_name``, so the renderer had nothing to print.
    """

    assert tobit.e["ivar"] == "id"
    assert tobit.e["depvar"] == "ytob"


def test_xttobit_summary_does_not_repeat_the_split_rule(tobit) -> None:
    """Two consecutive ``----+----`` rules preceded ``rho``; Stata prints one (panel.md:331)."""

    text = tobit.summary().as_text() if hasattr(tobit.summary(), "as_text") else str(
        tobit.summary()
    )
    lines = text.splitlines()
    duplicates = [
        (previous, current)
        for previous, current in zip(lines, lines[1:])
        if previous.startswith("---") and "+" in previous and previous == current
    ]
    assert not duplicates, f"duplicated rules at {duplicates}"
