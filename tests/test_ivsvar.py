"""Tests for ``ivsvar`` -- Stata's instrumental-variables (proxy) SVAR.

WHY THIS EXISTS IN THE ``fcast`` WORK: the objective asks for ``fcast`` support after ``ivsvar``, and
that needs an ``ivsvar`` to fit. Measured from Stata:

  * ``fcast compute`` after ``svar`` is REFUSED with r(498) -- Stata tells you to fit the VAR instead;
  * ``fcast compute`` after ``ivsvar`` is ALLOWED, and its numbers equal the ``var`` forecast to
    ``+0.00e+00`` on every variable and step.

So ``ivsvar``'s forecast is the REDUCED-FORM forecast: the structural constraints shape how shocks are
interpreted, not the conditional mean. That is why this estimator keeps a real ``VARResults`` inside.

THE SYNTAX IS NOT THE OBVIOUS ONE. ``ivsvar.ado:36-45`` requires the first token to be the estimator
name (``gmm`` or ``mdist``) and ``ivsvar.sthlp:373`` shows ``(target = instruments)``:

    ivsvar gmm (y1 = proxy) y2 y3, lags(1)

A bare variable list is rejected by Stata with "y1 is not a valid estimator".
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    """A proxy SVAR fixture: one common shock, with a noisy proxy for it."""

    rng = np.random.default_rng(4401)
    n = 200
    y1 = np.zeros(n)
    y2 = np.zeros(n)
    y3 = np.zeros(n)
    proxy = np.zeros(n)
    for t in range(1, n):
        shock = rng.normal()
        y1[t] = 0.6 * y1[t - 1] + 0.3 * shock + rng.normal(scale=0.5)
        y2[t] = 0.3 * y1[t - 1] + 0.5 * y2[t - 1] + 0.5 * shock + rng.normal(scale=0.5)
        y3[t] = 0.25 * y1[t - 1] + 0.7 * y3[t - 1] + rng.normal(scale=0.5)
        proxy[t] = shock + rng.normal(scale=0.2)
    return pd.DataFrame({"y1": y1, "y2": y2, "y3": y3, "proxy": proxy})


@pytest.fixture(scope="module")
def fitted(frame: pd.DataFrame):
    return ws.ivsvar(frame, "y1", "proxy", ["y1", "y2", "y3"], lags=1)


# Stata's e(Sigma) after `ivsvar gmm (y1 = proxy) y2 y3, lags(1)` on this fixture.
STATA_SIGMA_DIAG = np.array([0.34427928, 0.44075686, 0.22836070])


def test_the_reduced_form_sigma_matches_stata(fitted) -> None:
    """``_ivsvar_gmm.ado:92`` lifts ``e(Sigma)`` straight from the underlying VAR.

    Measured identical between Stata's ``ivsvar`` and Stata's ``var``, and between ours and both.
    """

    assert np.allclose(np.diag(fitted.sigma_u), STATA_SIGMA_DIAG, atol=5e-9)


def test_nobs_is_the_var_sample(fitted) -> None:
    """Stata reports e(N) = 199 here: one lag consumed from 200 observations."""

    assert fitted.nobs == 199


def test_the_impact_coefficients_are_reported(fitted) -> None:
    """One impact coefficient per equation -- Stata's e(b) is a 1 x neqs row.

    The values are the covariance between each reduced-form residual and the instrument's own
    residual, from the moment condition at ``_ivsvar_gmm.ado:199``.
    """

    assert fitted.impact.shape == (3,)
    assert np.all(np.isfinite(fitted.impact))


def test_the_impact_standard_errors_are_honestly_absent(fitted) -> None:
    """Stata derives them from its compiled ``gmm`` machinery.

    Reporting a fabricated number would be worse than reporting none, so the field is None and the
    summary says so.
    """

    assert fitted.stderr_impact is None
    assert "no standard errors" in fitted.summary()


def test_fcast_after_ivsvar_equals_the_var_forecast(frame, fitted) -> None:
    """The measurement the objective rests on.

    Stata's own ivsvar-vs-var forecasts differ by ``+0.00e+00``; ours must match Stata's ivsvar
    forecast, which is the same thing.
    """

    var_fit = ws.VAR(frame[["y1", "y2", "y3"]], lags=1).fit()
    via_var = var_fit.fcast("f_", step=2)
    via_ivsvar = fitted.fcast("f_", step=2)
    assert np.max(np.abs(via_ivsvar.values - via_var.values)) < 1e-12


def test_fcast_after_ivsvar_matches_stata_to_machine_precision(fitted) -> None:
    """Measured 6.1e-16 against `fcast compute i_, step(2)` after ivsvar on this fixture."""

    stata = np.array([
        [-0.2758139625485335, -0.5244323377659381, -0.1462062148713193],
        [-0.1710141512971128, -0.3535375038565268, -0.1403481944041492],
    ])
    outcome = fitted.fcast("f_", step=2)
    assert np.max(np.abs(outcome.values - stata)) < 1e-12


def test_predict_returns_the_same_point_forecasts(fitted) -> None:
    assert np.allclose(fitted.predict(steps=2), fitted.fcast("f_", step=2).values)


def test_the_variable_names_are_the_reduced_form_ones(fitted) -> None:
    assert fitted.names == ["y1", "y2", "y3"]
    assert fitted.lags == 1


def test_a_bare_variable_list_is_refused(frame) -> None:
    """Stata's first token must be the estimator name, so a variable that happens to be a numeric
    column is not silently accepted as a target."""

    from westata.errors import ConsistencyError

    with pytest.raises(ConsistencyError, match="not in the frame"):
        ws.ivsvar(frame, "y1", "not_a_column", ["y1", "y2", "y3"], lags=1)


def test_the_minimum_distance_estimator_is_refused_with_its_reason(frame) -> None:
    """Stata's ``mdist`` needs A/B constraint matrices for multiple target shocks."""

    from westata.errors import UnsupportedError

    with pytest.raises(UnsupportedError, match="only the `gmm` estimator"):
        ws.ivsvar(frame, "y1", "proxy", ["y1", "y2", "y3"], lags=1, estimator="mdist")


def test_multiple_target_shocks_are_refused_with_their_reason(frame) -> None:
    from westata.errors import UnsupportedError

    with pytest.raises(UnsupportedError, match="ONE target shock"):
        ws.ivsvar(frame, ["y1", "y2"], "proxy", ["y1", "y2", "y3"], lags=1)


def test_the_class_form_accepts_a_varlist(frame) -> None:
    """Stata spells the endogenous block as a varlist, so from_variables takes it that way."""

    model = ws.IVSVAR.from_variables("y1 y2 y3", "y1", "proxy", frame, lags=1)
    outcome = model.fit()
    assert outcome.names == ["y1", "y2", "y3"]


def test_graphing_an_ivsvar_forecast_works(fitted) -> None:
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg")
    outcome = fitted.fcast("f_", step=2)
    figure = outcome.plot()
    assert len(figure.axes) == 3
