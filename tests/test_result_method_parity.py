"""The result methods must accept every argument their module-level twins accept.

FOUND BY FOLLOWING UP ON THE ``irf_table`` DEFECT (round 218). That one was an entry point that could not accept the
object users actually hold. This file covers the same family of drift in the opposite direction: a method that exists
but silently accepts FEWER arguments than the free function it delegates to.

THE PATTERN: ``StataResults.estat_vce`` forwarded only ``correlation``, so ``result.estat_vce(equation=1)`` raised

    TypeError: estat_vce() got an unexpected keyword argument 'equation'

even though ``westata.postestimation.vce.estat_vce`` documents and implements ``equation``, ``block``, ``diag`` and
``format``. Five methods were in this state:

    estat_vce                    missing equation, block, diag, format
    estat_weak_instrument_robust missing ci, level
    predict                      missing nooffset
    nlcom                        missing df
    testnl                       missing df, mtest

Each now has the same parameter list as its function, and forwards it.

ONE MISTAKE WORTH PINNING: I first declared ``ci=None``/``level=None`` on the weak-instrument method, but the underlying
function has ``ci=False``/``level=0.95`` defaults, so passing None through made it do ``float(None)`` and broke 20 tests.
The defaults have to MATCH, not merely exist. The test below asserts the values, not just acceptance.
"""

from __future__ import annotations

import inspect

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: Pairs where the result method must mirror the free function's parameter list exactly.
PAIRS = [
    ("estat_vce", ()),
    ("estat_weak_instrument_robust", ()),
    ("predict", ()),
    ("nlcom", ()),
    ("testnl", ()),
]


@pytest.mark.parametrize("name", [pair[0] for pair in PAIRS])
def test_the_method_accepts_every_argument_the_function_does(name: str) -> None:
    """THE REGRESSION TEST: each of these raised TypeError for at least one argument."""

    function = getattr(ws, name)
    method = getattr(ws.StataResults, name)
    function_params = [
        parameter
        for parameter in inspect.signature(function).parameters
        if parameter != "result"
    ]
    method_params = [
        parameter
        for parameter in inspect.signature(method).parameters
        if parameter != "self"
    ]
    missing = [parameter for parameter in function_params if parameter not in method_params]
    assert not missing, f"StataResults.{name} cannot accept {missing}"


@pytest.mark.parametrize("name", [pair[0] for pair in PAIRS])
def test_the_defaults_match_the_function(name: str) -> None:
    """A parameter that EXISTS but defaults differently is the subtler bug: passing the method's default through
    changes behaviour. Measured: ci/level declared as None against the function's False/0.95 broke 20 tests."""

    function = inspect.signature(getattr(ws, name)).parameters
    method = inspect.signature(getattr(ws.StataResults, name)).parameters
    for parameter, spec in function.items():
        # A required positional (default is inspect.Parameter.empty) has no default to compare; the method
        # legitimately gives it one (predict(exog=None) defaults to the stored design).
        if spec.default is inspect.Parameter.empty:
            continue
        if parameter == "result" or parameter not in method:
            continue
        assert method[parameter].default == spec.default, (
            f"{name}({parameter}): method default {method[parameter].default!r} "
            f"differs from function default {spec.default!r}"
        )


def test_weakrobust_defaults_are_the_documented_values() -> None:
    """Stated numerically because the None-for-0.95 mistake is easy to repeat."""

    parameters = inspect.signature(
        ws.StataResults.estat_weak_instrument_robust
    ).parameters
    assert parameters["level"].default == 0.95
    assert parameters["ci"].default is False


def test_a_weakrobust_fit_still_runs_with_no_arguments() -> None:
    """The end-to-end check that the defaults are usable, not merely equal."""

    rng = np.random.default_rng(4401)
    n = 120
    x = rng.normal(size=n)
    z = 0.6 * x + rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    frame = pd.DataFrame({"y": y, "x": x, "z": z})
    z = rng.normal(size=n)
    v = rng.normal(size=n)
    x = 0.6 * z + v
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    ones = np.ones((n, 1))
    fitted = ws.IV2SLS(y, ones, x.reshape(-1, 1), z.reshape(-1, 1)).fit()
    result = fitted.estat_weak_instrument_robust()
    assert np.isfinite(float(result.pvalue))


def test_predict_nooffset_is_accepted_and_defaults_off() -> None:
    parameters = inspect.signature(ws.StataResults.predict).parameters
    assert "nooffset" in parameters
    assert parameters["nooffset"].default is False


def test_nlcom_df_is_accepted() -> None:
    assert "df" in inspect.signature(ws.StataResults.nlcom).parameters


def test_testnl_df_and_mtest_are_accepted() -> None:
    parameters = inspect.signature(ws.StataResults.testnl).parameters
    assert "df" in parameters
    assert "mtest" in parameters


def test_estat_vce_accepts_the_matrix_shaping_arguments() -> None:
    parameters = inspect.signature(ws.StataResults.estat_vce).parameters
    for name in ("equation", "block", "diag", "format"):
        assert name in parameters
