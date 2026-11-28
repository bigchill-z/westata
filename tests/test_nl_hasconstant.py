"""``nl ..., hasconstant(name)``: an explicit constant-term declaration.

MEASURED on StataNow 19.5 (150 rows, `nl (y = {b0} * exp(-{b1}*x))`):

    setting              df_m   r2
    default              2      .9983335
    hasconstant(b0)      1      .9917384
    hasconstant(b1)      1      .9917384

THE OPTION DECLARES THAT THE MODEL HAS A CONSTANT TERM, NOT WHICH PARAMETER IT IS. That is why b0 and b1 give identical
results, and why the name is only checked for membership. Four facts were measured, and each has a test below:

    hasconstant(b2) on a model with only b0,b1 -> the name IS validated
    hasconstant(b0) vs hasconstant(b1)         -> which name is irrelevant
    hasconstant(b0 b1)                         -> only one name (checked at construction, not here)
    hasconstant(...) with noconstant           -> mutually exclusive

AND THE EFFECT ONLY APPEARS WHEN THE INFERENCE SAID THERE WAS NO CONSTANT: a model that already implies one is unchanged by the
option. `noconstant` alone leaves df_m alone, so it is accepted and does nothing rather than being an error.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame() -> pd.DataFrame:
    rng = np.random.default_rng(4401)
    n = 150
    x = rng.normal(size=n)
    return pd.DataFrame({"y": 2.0 * np.exp(-0.5 * x) + rng.normal(scale=0.1, size=n), "x": x})


def test_the_default_infers_no_constant_here() -> None:
    fitted = ws.Nl.from_formula("y = {b0} * exp(-{b1}*x)", _frame()).fit()

    assert float(fitted.e["df_m"]) == pytest.approx(2.0)
    assert float(fitted.e["r2"]) == pytest.approx(0.9983335, abs=1e-7)


def test_hasconstant_declares_a_constant_and_moves_df_m() -> None:
    fitted = ws.Nl.from_formula("y = {b0} * exp(-{b1}*x)", _frame()).fit(hasconstant="b0")

    assert float(fitted.e["df_m"]) == pytest.approx(1.0)
    assert float(fitted.e["r2"]) == pytest.approx(0.9917384, abs=1e-7)


def test_which_name_is_given_does_not_matter() -> None:
    """THE DISTINGUISHING MEASUREMENT. If the option meant "this parameter is the constant", b0 and b1 would differ.

    They do not: Stata returns df_m 1 and r2 .9917384 for both. An implementation that interpreted the name positionally would
    pass a single-name test and fail here.
    """

    for name in ("b0", "b1"):
        fitted = ws.Nl.from_formula("y = {b0} * exp(-{b1}*x)", _frame()).fit(hasconstant=name)
        assert float(fitted.e["df_m"]) == pytest.approx(1.0), name
        assert float(fitted.e["r2"]) == pytest.approx(0.9917384, abs=1e-7), name


def test_the_name_is_validated() -> None:
    with pytest.raises(Exception, match="not found among parameters"):
        ws.Nl.from_formula("y = {b0} * exp(-{b1}*x)", _frame()).fit(hasconstant="b2")


def test_it_is_mutually_exclusive_with_noconstant() -> None:
    with pytest.raises(Exception, match="cannot be combined"):
        ws.Nl.from_formula("y = {b0} * exp(-{b1}*x)", _frame()).fit(
            hasconstant="b0", noconstant=True
        )


def test_the_coefficients_are_untouched() -> None:
    """Only the degrees-of-freedom accounting moves; the estimate must not.

    Stata reports the same e(ll) and e(rmse) with and without the option, which is what makes it a reporting override rather than
    a model change.
    """

    plain = ws.Nl.from_formula("y = {b0} * exp(-{b1}*x)", _frame()).fit()
    declared = ws.Nl.from_formula("y = {b0} * exp(-{b1}*x)", _frame()).fit(hasconstant="b0")

    for name in plain.param_names:
        assert float(plain.params[name]) == pytest.approx(float(declared.params[name]), abs=1e-9)
    assert float(plain.e["ll"]) == pytest.approx(float(declared.e["ll"]), abs=1e-9)
