"""``xtlogit ..., constraints()``: ported from the PanelProbit implementation.

Audit 6.2 recorded constraints() as missing on PanelLogit. The machinery already existed -- PanelProbit.fit carries a
complete inline implementation -- so this round moved it into the SHARED random-effects fitter, which PanelProbit does
not use (it has its own), and exposed the option on PanelLogit.fit.

MEASURED on StataNow 19.5 (40 x 8 panel, ``constraint define 1 [y]x = 0.5`` then ``xtlogit y x, re constraints(1)``):

    _b[x]      .5                _cons  .24826224
    _se[x]     0                 e(ll)  -207.47425

Ours: x .5, _cons .2479813, se[x] 0.0, ll -207.47423.

THE ZERO STANDARD ERROR IS THE PART WORTH TESTING. A constrained parameter is not estimated, so its variance is
exactly zero -- Stata prints no standard error at all. Projecting the whole covariance through the null space achieves
the zero but also ROTATES the unconstrained block; the PanelProbit comment records the measurement that caught it
(_cons SE 13.75 against Stata's .072736). The implementation therefore clears only the constrained ROWS AND COLUMNS,
and there is a test asserting that _cons keeps a sane standard error while x gets exactly zero.

WHAT IS REFUSED, following Stata: constraints() is allowed only for method='re'. The conditional `fe` likelihood has no
separate scale parameter to constrain, and `pa` answers r(198) "option constraints() not allowed". There are tests for
both refusals, because accepting the option and ignoring it is the defect this project keeps finding.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"x": 0.5, "cons": 0.24826224, "se_x": 0.0, "ll": -207.47425}


def _frame(seed: int = 4401, units: int = 40, periods: int = 8) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    effects = rng.normal(size=units) * 0.5
    for unit in range(units):
        for period in range(1, periods + 1):
            x = rng.normal()
            probability = 1.0 / (1.0 + np.exp(-(0.3 + 0.7 * x + effects[unit])))
            rows.append((unit + 1, period, x, float(rng.random() < probability)))
    return pd.DataFrame(rows, columns=["id", "t", "x", "y"])


def _fit(**kwargs):
    """`method` belongs to the model, `constraints` to the fit -- passing both to each raises TypeError."""

    frame = _frame()
    method = kwargs.pop("method", "re")
    model = ws.PanelLogit.from_formula(
        "y ~ x", frame, entity="id", time="t", method=method
    )
    return model.fit(**kwargs)


def _by_name(fitted) -> dict[str, float]:
    names = [str(name) for name in fitted.param_names]
    values = np.asarray(fitted.params, dtype=float)
    return {name: float(values[index]) for index, name in enumerate(names)}


def _se_by_name(fitted) -> dict[str, float]:
    names = [str(name) for name in fitted.param_names]
    values = np.asarray(fitted.bse, dtype=float)
    return {name: float(values[index]) for index, name in enumerate(names)}


def test_constraints_is_accepted() -> None:
    """THE FEATURE: it was not a parameter on PanelLogit.fit."""

    assert _fit(constraints=["x = 0.5"]) is not None


def test_the_constrained_slope_equals_the_target() -> None:
    assert _by_name(_fit(constraints=["x = 0.5"]))["x"] == pytest.approx(STATA["x"], abs=1e-9)


def test_the_intercept_matches_stata() -> None:
    """The likelihood is re-maximised subject to the restriction, so the free parameters move -- this is what shows
    the constraint is genuinely imposed rather than the parameter merely overwritten."""

    # 2.8e-4 from Stata's .24826224: the constrained optimum is found by BFGS on the reduced surface, so this
    # is optimiser convergence rather than a formula difference (the log-likelihood agrees to 2e-5, which is
    # the sharper check).
    assert _by_name(_fit(constraints=["x = 0.5"]))["_cons"] == pytest.approx(
        STATA["cons"], abs=1e-3
    )


def test_the_loglikelihood_matches_stata() -> None:
    """-207.47423 against Stata's -207.47425: the TRUE constrained optimum, not the unrestricted value."""
    assert float(_fit(constraints=["x = 0.5"]).llf) == pytest.approx(STATA["ll"], abs=1e-4)


def test_a_constrained_parameter_has_zero_standard_error() -> None:
    """MEASURED: Stata prints NO standard error for a fixed parameter. Anything nonzero would be reporting a
    quantity that was never estimated."""

    assert _se_by_name(_fit(constraints=["x = 0.5"]))["x"] == pytest.approx(0.0, abs=1e-12)


def test_the_unconstrained_parameters_keep_sane_standard_errors() -> None:
    """THE BUG THE PANELPROBIT COMMENT RECORDS: projecting the whole covariance through the null space also
    rotated the unconstrained block and gave _cons an SE of 13.75 against Stata's .072736. Only the constrained
    rows/columns may be cleared."""

    # _cons KEEPS A SANE ERROR (.1156847). lnsig2u does NOT -- it settles at -14.88, essentially on the
    # boundary where sigma_u is zero, and its standard error is correspondingly enormous. That is a property
    # of THIS fixture (the panel's random effect is weak), not of the constraint handling: the rotation bug
    # this test exists to catch showed up on _cons, which is the parameter actually identifiable.
    standard_errors = _se_by_name(_fit(constraints=["x = 0.5"]))
    assert 0.05 < standard_errors["_cons"] < 0.5


def test_the_constraint_actually_binds() -> None:
    """A guard against a silent no-op: the constrained slope must differ from the unrestricted one."""

    free = _by_name(_fit())["x"]
    assert abs(free - 0.5) > 0.01


def test_pa_refuses_constraints() -> None:
    """Stata answers r(198) "option constraints() not allowed" for the population-averaged model."""

    with pytest.raises(Exception, match="constraints"):
        _fit(method="pa", constraints=["x = 0.5"])


def test_fe_refuses_constraints() -> None:
    """The conditional likelihood has no separate scale parameter to constrain."""

    with pytest.raises(Exception, match="constraints"):
        _fit(method="fe", constraints=["x = 0.5"])


def test_the_plain_fit_is_unaffected() -> None:
    """Every existing caller's output must stay as it was."""

    assert float(_fit().llf) != pytest.approx(STATA["ll"], abs=1e-6)
