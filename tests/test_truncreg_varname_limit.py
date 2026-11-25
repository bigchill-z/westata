"""``truncreg`` with a VARIABLE as the truncation limit: ``ll(varname)`` / ``ul(varname)``.

Audit 5.10 recorded ``ll``/``ul`` as accepted with SCALARS only, noting the ``varname`` form was missing.

MEASURED on StataNow 19.5 (400 observations, per-row lower limits drawn as ``0.5 * exp(0.2 z)``):

    truncreg y x, ll(0.5)      x 1.3120837   _cons -1.4796169   /sigma 1.5593569
                               e(ll) -248.85799   e(N) 337
    truncreg y x, ll(lo)       x 5.2383305   _cons -12.75907    /sigma 2.9008899
                               e(ll) -207.60081   e(N) 400

TWO THINGS DIFFER, NOT ONE. The estimates change completely -- the per-row limit is a different model, not a
re-parameterisation -- AND ``e(N)`` becomes the FULL sample (400 against 337), because with a varying limit an
observation is retained whenever its own limit admits it, so nothing is dropped globally.

Ours reproduces both: e(ll) -207.60081 exactly and e(N) 400 for the variable form, with the coefficients agreeing
to about 1e-5 (the optimiser's convergence, not a formula difference).

WHY THIS NEEDED MORE THAN A TYPE WIDENING: the likelihood coerced the limits with ``float()``, which raises on an
array. Three places had to learn about vectors -- the constructor's ordering check (which must only fire for a
SCALAR pair), the resolver that turns a column name into values on the estimation rows, and ``_loglike_with``,
which now builds a length-n limit vector.

A SILENT MISALIGNMENT WAS THE REAL RISK and is refused explicitly: a per-row limit vector of the wrong length
would pair each observation with another row's truncation point, which no shape check downstream could detect.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {
    "scalar": {"x": 1.3120837, "cons": -1.4796169, "sigma": 1.5593569, "ll": -248.85799, "n": 337},
    "varname": {"x": 5.2383305, "cons": -12.75907, "sigma": 2.9008899, "ll": -207.60081, "n": 400},
}


def _frame(seed: int = 4401, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    lower = np.exp(0.2 * rng.normal(size=n)) * 0.5
    y = np.maximum(1.0 + 0.5 * x + rng.normal(size=n), lower + 1e-6)
    return pd.DataFrame({"y": y, "x": x, "lo": lower})


def _fit(**kwargs):
    return ws.TruncatedRegress.from_formula("y ~ x", _frame(), **kwargs).fit()


def _values(fitted) -> tuple[float, float, float]:
    params = np.asarray(fitted.params, dtype=float)
    return float(params[1]), float(params[0]), float(params[-1])


def test_the_scalar_form_still_matches_stata() -> None:
    """The fixture guard: the variable form is compared against a different model, so the baseline has to be
    right first."""

    x, cons, sigma = _values(_fit(lower=0.5))
    assert x == pytest.approx(STATA["scalar"]["x"], abs=1e-5)
    assert cons == pytest.approx(STATA["scalar"]["cons"], abs=1e-5)
    assert sigma == pytest.approx(STATA["scalar"]["sigma"], abs=1e-5)


def test_the_scalar_form_drops_the_rows_outside_the_limit() -> None:
    assert int(_fit(lower=0.5).nobs) == STATA["scalar"]["n"]


def test_a_variable_name_is_accepted() -> None:
    """THE FEATURE: a string was previously rejected or coerced away."""

    assert _fit(lower="lo") is not None


def test_the_variable_form_matches_stata() -> None:
    x, cons, sigma = _values(_fit(lower="lo"))
    assert x == pytest.approx(STATA["varname"]["x"], abs=1e-4)
    assert cons == pytest.approx(STATA["varname"]["cons"], abs=1e-4)
    assert sigma == pytest.approx(STATA["varname"]["sigma"], abs=1e-4)


def test_the_variable_form_loglikelihood_matches_stata() -> None:
    """-207.60081 to every printed digit, which is the sharpest check available."""

    e = dict(getattr(_fit(lower="lo"), "e", {}) or {})
    assert float(e["ll"]) == pytest.approx(STATA["varname"]["ll"], abs=1e-5)


def test_the_variable_form_keeps_the_full_sample() -> None:
    """THE SECOND DIFFERENCE, and the one a reader would not predict: with a per-row limit nothing is dropped
    globally, so e(N) is 400 against the scalar form's 337."""

    assert int(_fit(lower="lo").nobs) == STATA["varname"]["n"]


def test_the_two_forms_are_genuinely_different_models() -> None:
    """A guard against the string being silently ignored: if it were, the estimates would coincide."""

    scalar = np.asarray(_fit(lower=0.5).params, dtype=float)
    variable = np.asarray(_fit(lower="lo").params, dtype=float)
    assert not np.allclose(scalar, variable, atol=1e-2)


def test_an_unknown_column_is_refused() -> None:
    """A silently dropped limit would fit a different model, so the name has to resolve."""

    with pytest.raises(Exception, match="lo2|not in the data"):
        _fit(lower="lo2")


def test_an_array_of_the_wrong_length_is_refused() -> None:
    """THE MISALIGNMENT GUARD. A per-row limit vector of the wrong length would pair each observation with
    another row's truncation point -- a defect no downstream shape check could see."""

    frame = _frame()
    with pytest.raises(Exception):
        ws.TruncatedRegress(
            frame["y"].to_numpy(float)[:100],
            np.column_stack([np.ones(100), frame["x"].to_numpy(float)[:100]]),
            lower=frame["lo"].to_numpy(float),  # 400 values against 100 rows
        )
