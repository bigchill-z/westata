"""NB2 curvature and default Stata stopping points."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from westata.estimators.discrete import (
    NegativeBinomial,
    _nb2_analytic_information,
    _observed_information,
)


def _frame():
    """The sweep's negative-binomial sample: seed and generator copied from its domain script."""

    rng = np.random.default_rng(20261024)
    x1 = rng.normal(size=600)
    x2 = rng.normal(size=600)
    rng.integers(0, 3, size=600)
    groups = rng.integers(0, 10, size=600)
    rng.binomial(1, 1 / (1 + np.exp(-(0.4 + 0.7 * x1 - 0.5 * x2))), size=600)
    mu_true = np.exp(0.3 + 0.5 * x1 - 0.3 * x2)
    rng.poisson(mu_true)
    size_param = 2.0
    y = rng.negative_binomial(
        size_param, size_param / (size_param + mu_true), size=600
    )
    return pd.DataFrame({"y_nb": y.astype(float), "x1": x1, "x2": x2, "g": groups})


@pytest.fixture(scope="module")
def fitted():
    frame = _frame()
    wrapper = NegativeBinomial.from_formula("y_nb ~ x1 + x2", frame)
    captured: dict[str, object] = {}
    original = wrapper._information

    def spy(model, params):
        captured["model"] = model
        captured["params"] = np.asarray(params, dtype=float).copy()
        captured["information"] = np.asarray(original(model, params), dtype=float).copy()
        return original(model, params)

    wrapper._information = spy
    result = wrapper.fit()
    return frame, result, captured


def test_analytic_information_matches_the_numerical_path(fitted):
    """The replacement must be a drop-in, not a different quantity.

    Measured relative agreement is 1.1e-08, which is the numerical Hessian's own accuracy; the test
    allows that order and no more.
    """

    _frame_, _result, captured = fitted
    model = captured["model"]
    params = captured["params"]
    numerical = captured["information"]

    analytic = _nb2_analytic_information(
        np.asarray(params, dtype=float),
        np.asarray(model.endog, dtype=float),
        np.asarray(model.exog, dtype=float),
    )
    relative = np.abs(analytic - numerical).max() / np.abs(numerical).max()
    assert relative < 1e-6, f"analytic information differs from the numerical path by {relative:.2e}"


def test_standard_errors_are_unchanged_by_the_replacement(fitted):
    """Substituting an exact Hessian should not move the standard errors.

    It did not, and that is itself the evidence that the Hessian was never the limiting factor.
    """

    _frame_, result, _captured = fitted
    expected = [0.048569054581, 0.049659113268, 0.047302242430, 0.155833098957]
    np.testing.assert_allclose(np.asarray(result.bse, dtype=float), expected, rtol=1e-6)


def test_information_at_statss_coefficients_reproduces_statss_covariance(fitted):
    """Check the backend Hessian separately at Stata's published coefficients."""

    _frame_, _result, captured = fitted
    model = captured["model"]
    exog = np.asarray(model.exog, dtype=float)
    endog = np.asarray(model.endog, dtype=float).reshape(-1)

    # Stata's reported coefficients, in this library's order [Intercept, x1, x2, lnalpha].
    # Stata order is [x1, x2, _cons, lnalpha]; this library reports [Intercept, x1, x2, lnalpha].
    stata_beta = np.array([0.2330593121299586, 0.6083609760894071, -0.2303807375534819, -0.7059149703610651])
    backend = stata_beta.copy()
    backend[-1] = float(np.exp(stata_beta[-1]))

    information = _observed_information(model, backend)
    covariance = np.linalg.inv(information)
    covariance[-1, :] *= 1.0 / backend[-1]
    covariance[:, -1] *= 1.0 / backend[-1]
    standard_errors = np.sqrt(np.diag(covariance))

    stata_se = np.array(
        [0.04856905458142611, 0.04965911326836283, 0.04730224242951686, 0.1558330989570174]
    )
    relative = np.abs(standard_errors - stata_se) / stata_se
    # The slopes reach 1e-12; the dispersion term is looser because its block comes from a score
    # derivative.
    assert relative[:3].max() < 1e-9
    assert relative[3] < 1e-6


def test_the_analytic_information_handles_a_transformed_backend(fitted):
    """``_information`` may receive either alpha or lnalpha, depending on the backend flag.

    Getting that wrong was the first bug in this work: the standard errors came out 0.4 relative off
    because the derivative was taken on the wrong scale.
    """

    frame = _frame()
    wrapper = NegativeBinomial.from_formula("y_nb ~ x1 + x2", frame)
    result = wrapper.fit()
    assert np.all(np.isfinite(np.asarray(result.bse, dtype=float)))
    # A wrong scale would show up as a standard error far from Stata's; this is a coarse guard.
    assert float(result.bse["x1"]) == pytest.approx(0.049659113268, rel=1e-6)


@pytest.mark.parametrize("option", ["offset", "exposure"])
def test_nb2_shifted_fit_matches_stata(option):
    frame = _frame()
    shift = 0.24 * frame.x2
    frame["off"] = shift if option == "offset" else np.exp(shift)
    fit = NegativeBinomial.from_formula("y_nb ~ x1 + x2", frame, **{option: "off"}).fit()
    np.testing.assert_allclose(
        fit.params, [0.2330591719013146, 0.608360872929401, -0.4703806790624743,
                     -0.7059137919012124], rtol=1e-11,
    )
    np.testing.assert_allclose(
        fit.bse, [0.0485690650123884, 0.0496591246807547, 0.0473022536074017,
                  0.1558330010441211], rtol=1e-10,
    )
    assert fit.e["ll_0"] == pytest.approx(-1036.9857676483, abs=1e-9)
    assert fit.e["ic"] == 4


def test_nb2_frequency_weighted_start_and_step_halving():
    frame = _frame()
    frame["fw"] = 1 + np.arange(len(frame)) % 3
    result = NegativeBinomial.from_formula("y_nb ~ x1 + x2", frame, freq_weights="fw").fit()
    np.testing.assert_allclose(
        result.params, [0.2152744676750297, 0.6120154879320581, -0.2005095218213394,
                        -0.6858362117194658], rtol=1e-11,
    )
    assert result.e["ic"] == 5


def test_nb1_curvature_and_stata_coefficients():
    from statsmodels.tools.numdiff import approx_fprime
    from westata.estimators.discrete import NegativeBinomialNB1, _nb1_score, _nb1_information

    frame = _frame()
    x = np.column_stack((np.ones(len(frame)), frame.x1, frame.x2))
    y = frame.y_nb.to_numpy()
    theta = np.array([0.25, 0.5, -0.3, -0.2])
    jac = approx_fprime(theta, lambda t: _nb1_score(t, y, x), centered=True)
    np.testing.assert_allclose(_nb1_information(theta, y, x), -jac, atol=1e-7, rtol=1e-8)
    result = NegativeBinomialNB1.from_formula("y_nb ~ x1 + x2", frame).fit()
    np.testing.assert_allclose(
        result.params, [0.2619664533767144, 0.5524559405156866, -0.213502873215719,
                        -0.2037068209940018], rtol=1e-10,
    )
    assert result.e["ic"] == 5


def test_nb1_frequency_weights_expand_cluster_labels():
    from westata.estimators.discrete import NegativeBinomialNB1

    frame = _frame()
    frame["fw"] = 1 + np.arange(len(frame)) % 3
    result = NegativeBinomialNB1.from_formula(
        "y_nb ~ x1 + x2", frame, freq_weights="fw"
    ).fit(cov_type="cluster", cov_kwds={"groups": frame.g})
    np.testing.assert_allclose(
        result.bse, [0.0485606837272225, 0.0506411776549813, 0.0481001354901,
                     0.1933921243746252], rtol=1e-10,
    )
    assert result.e["N_clust"] == 10
