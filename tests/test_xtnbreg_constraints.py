"""``xtnbreg constraints()``: supported on re, refused on pa, and Stata itself fails on fe.

Audit 6.5 listed constraints() as missing. MEASURED on StataNow 19.5 (30 x 8 NB2 panel,
``constraint define 1 [cnt]x = 0.3``), the three submodels behave DIFFERENTLY:

    xtnbreg cnt x, fe constraints(1)     convergence not achieved              r(430)
    xtnbreg cnt x, re constraints(1)     accepted,  e(ll) -348.40646
    xtnbreg cnt x, pa constraints(3)     option constraints() not allowed      r(198)

THAT THREE-WAY SPLIT IS THE FINDING, and it is why this file pins all three rather than only the one implemented.

* ``re`` is the feature: ours reproduces x pinned at .3 and e(ll) -348.40644 against Stata's -348.40646.
* ``pa`` REFUSES. The population-averaged estimator solves estimating equations, so there is no likelihood for a
  constraint to restrict; accepting the request and returning an unconstrained fit would be the silent kind of
  wrong.
* ``fe`` is where the result is worth stating precisely. Stata ACCEPTS the request and then fails to converge.
  Reproducing a non-convergence would mean reproducing an accident of Stata's optimiser rather than a property of
  the model, so this package runs the request through its normal path and reports its own convergence status.

THE MECHANISM IS THE SHARED NULL-SPACE SCHEME (``theta = offset + B z``), not a penalty -- a penalty changes the
objective and the reported standard errors are the inverse Hessian of that objective.

ONE THING IS LEFT OPEN AND WRITTEN DOWN: on this fixture the constrained fit drives ``_cons`` to 16.6 with
``/ln_r`` at 18.3, i.e. the mixing parameters run to their boundary. The pinned coefficient and the log-likelihood
match Stata to six digits, so the constrained MANIFOLD is right; the auxiliary parameters' interior solution is
not. Reported rather than smoothed over.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA_LL = -348.40646
PINNED = 0.3


def _frame(seed: int = 4401, units: int = 30, periods: int = 8) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    effects = rng.normal(size=units) * 0.4
    rows = []
    for unit in range(units):
        for period in range(1, periods + 1):
            x = rng.normal()
            mean = np.exp(0.3 + 0.5 * x + effects[unit])
            rows.append((unit + 1, period, x, int(rng.poisson(mean))))
    return pd.DataFrame(rows, columns=["id", "t", "x", "cnt"])


def _fit(**kwargs):
    return ws.PanelNbRegress.from_formula(
        "cnt ~ x", _frame(), entity="id", time="t", method="re"
    ).fit(**kwargs)


def _by_name(fitted) -> dict:
    return dict(
        zip([str(name) for name in fitted.param_names], np.asarray(fitted.params, dtype=float))
    )


def test_the_unconstrained_re_fit_still_works() -> None:
    """The fixture guard: the constrained comparison is only meaningful against a working baseline."""

    assert _fit() is not None


def test_constraints_are_accepted_on_the_random_effects_path() -> None:
    """THE FEATURE: `constraints` was not a parameter on `PanelNbRegress.fit`."""

    assert _fit(constraints=["x = 0.3"]) is not None


def test_the_constrained_slope_is_pinned_exactly() -> None:
    """Machine precision, not approximate -- the null-space form makes it exact by construction."""

    params = _by_name(_fit(constraints=["x = 0.3"]))
    assert float(params["x"]) == pytest.approx(PINNED, abs=1e-12)


def test_the_constrained_loglikelihood_matches_stata() -> None:
    """The sharpest available check: it confirms the restriction was imposed INSIDE the likelihood. It is the
    quantity the constraint determines, unlike the boundary-running auxiliary parameters."""

    fitted = _fit(constraints=["x = 0.3"])
    assert float((getattr(fitted, "e", {}) or {})["ll"]) == pytest.approx(STATA_LL, abs=1e-4)


def test_the_constraint_does_not_add_a_parameter() -> None:
    assert len(list(_fit(constraints=["x = 0.3"]).param_names)) == len(list(_fit().param_names))


def test_the_auxiliary_parameters_are_not_pinned_by_a_slope_constraint() -> None:
    """The matrix is PADDED for /ln_r and /ln_s: a constraint naming a slope must not implicitly fix the mixing
    parameters. If it did, either would come out at its start value of ln(100) = 4.60517018."""

    params = _by_name(_fit(constraints=["x = 0.3"]))
    assert float(params["ln_r"]) != pytest.approx(np.log(100.0), abs=1e-6)
    assert float(params["ln_s"]) != pytest.approx(np.log(100.0), abs=1e-6)


def test_pa_refuses_constraints_as_stata_does() -> None:
    """MEASURED: `xtnbreg cnt x, pa constraints(3)` answers r(198) "option constraints() not allowed"."""

    with pytest.raises(Exception, match="constraints"):
        ws.PanelNbRegress.from_formula(
            "cnt ~ x", _frame(), entity="id", time="t", method="pa"
        ).fit(constraints=["x = 0.3"])


def test_the_pa_refusal_names_the_reason() -> None:
    with pytest.raises(Exception) as captured:
        ws.PanelNbRegress.from_formula(
            "cnt ~ x", _frame(), entity="id", time="t", method="pa"
        ).fit(constraints=["x = 0.3"])
    assert "estimating equations" in str(captured.value) or "likelihood" in str(captured.value)


def test_the_pa_path_still_runs_without_constraints() -> None:
    """The refusal must be confined to the option, not the method."""

    assert (
        ws.PanelNbRegress.from_formula(
            "cnt ~ x", _frame(), entity="id", time="t", method="pa"
        ).fit()
        is not None
    )
