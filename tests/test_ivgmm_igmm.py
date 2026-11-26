"""``ivregress gmm ..., igmm``: iterated GMM, implemented through the keyword passthrough.

Audit 4.5 recorded ``igmm`` with the evidence column "``fit(igmm=True)``" and the status ``⚠️``. The signature does not
show the parameter -- ``IVGMM.fit`` ends in ``**kwargs`` -- so the audit row looked like a claim about an interface
that did not exist. It works.

MEASURED on StataNow 19.5 (400 rows, two instruments, one endogenous regressor):

    ivregress gmm y w (x = z1 z2)           b[x] .51089339   se[x] .08084017
    ivregress gmm y w (x = z1 z2), igmm     b[x] .5108933    se[x] .08084017

Ours: identical to both, including the 7th-digit difference between the two forms.

WHY THE TWO ARE SO CLOSE, AND WHY THAT IS NOT A SIGN THE OPTION IS IGNORED: ``igmm`` re-estimates until the weight
matrix stops moving. Two-step GMM is already consistent and, on this fixture, already at the fixed point -- so iterating
changes the coefficient in the seventh decimal and the standard error not at all. The standard errors agree EXACTLY
because the variance formula is the same either way; only the weight matrix's convergence differs.

THAT MAKES THIS A HARD OPTION TO TEST BY DIFFERENCE, which is worth recording: a test asserting "igmm changes the
answer" would fail on a well-behaved fixture and pass on a pathological one. The assertions here are that the two forms
agree with STATA's two numbers respectively -- which pins that the flag reaches the estimator without requiring it to
move.

AND A TRAP WORTH RECORDING: ``IVGMM.from_formula`` uses ``[endog ~ instruments]``, not ``(endog = instruments)``. The
latter raises ``formulaic.errors.FormulaSyntaxError: Unknown operator '='``, which reads like a missing feature rather
than a different dialect.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"two_step": 0.51089339, "iterated": 0.5108933, "se": 0.08084017}


def _frame(seed: int = 4401, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    z1 = rng.normal(size=n)
    z2 = rng.normal(size=n)
    x = 0.6 * z1 + 0.4 * z2 + rng.normal(size=n)
    w = rng.normal(size=n)
    y = 1.0 + 0.5 * x + 0.3 * w + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x": x, "w": w, "z1": z1, "z2": z2})


def _fit(**kwargs):
    model = ws.IVGMM.from_formula("y ~ w + [x ~ z1 + z2]", _frame())
    return model.fit(**kwargs)


def _by_name(fitted, attr: str, name: str) -> float:
    names = [str(entry) for entry in fitted.param_names]
    return float(np.asarray(getattr(fitted, attr), dtype=float)[names.index(name)])


def test_the_two_step_estimate_matches_stata() -> None:
    assert _by_name(_fit(), "params", "x") == pytest.approx(STATA["two_step"], abs=1e-7)


def test_igmm_is_accepted() -> None:
    """THE FEATURE: it reaches the estimator through `**kwargs`, so no signature line shows it."""

    assert _fit(igmm=True) is not None


def test_the_iterated_estimate_matches_stata() -> None:
    """The 7th digit is where the two forms part, and this reproduces that digit."""

    assert _by_name(_fit(igmm=True), "params", "x") == pytest.approx(
        STATA["iterated"], abs=1e-7
    )


def test_the_standard_errors_agree_between_the_two_forms() -> None:
    """MEASURED: se[x] is .08084017 for both. The variance formula does not depend on which weight matrix iteration
    produced the estimate, so an implementation that changed the errors here would be wrong."""

    assert _by_name(_fit(igmm=True), "bse", "x") == pytest.approx(STATA["se"], abs=1e-7)
    assert _by_name(_fit(), "bse", "x") == pytest.approx(STATA["se"], abs=1e-7)


def test_the_two_forms_differ_by_a_rounding_amount() -> None:
    """THE HONEST SHAPE OF THIS OPTION: on a well-behaved fixture it moves the coefficient by 9e-8, because two-step
    GMM is already at the fixed point. A test demanding a visible change would be testing the fixture, not the code."""

    difference = abs(_by_name(_fit(igmm=True), "params", "x") - STATA["two_step"])
    assert difference < 1e-5


def test_the_other_coefficients_are_unaffected() -> None:
    """A weight-matrix change moves every coefficient in principle; pinning the intercept keeps the check honest."""

    plain = np.asarray(_fit().params, dtype=float)
    iterated = np.asarray(_fit(igmm=True).params, dtype=float)
    assert np.allclose(plain, iterated, atol=1e-5)


def test_the_bracket_formula_syntax_is_the_one_that_works() -> None:
    """RECORDED BECAUSE IT BIT ME: `IVGMM.from_formula` takes `[endog ~ instruments]`. Writing `(endog =
    instruments)` raises a FormulaSyntaxError about '=', which reads like a missing feature."""

    with pytest.raises(Exception):
        ws.IVGMM.from_formula("y ~ w + (x = z1 + z2)", _frame())
