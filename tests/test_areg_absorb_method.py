"""``areg, absorb(, method)``: halperin and cimmino are accepted, and measurably agree.

Audit 4.3 listed `absorb(, method)` with the `halperin`/`cimmino` sub-options as missing.

WHAT THEY ARE. `areg.sthlp:185-195` documents both as APM (alternating projection method) variants, used only
when MORE THAN ONE variable is absorbed:

    halperin, the default, uses the product of the projection matrices.
    cimmino uses the mean of the projection matrices.
    The two methods typically perform similarly.

WHAT THEY ARE NOT: they do not change the estimator. MEASURED on StataNow 19.5 on two shapes --

    30 x 30 crossed effects, 900 rows      halperin b .5662975 se .0349026
                                          cimmino  b .5662975 se .0349026   IDENTICAL
    8 x 40 unbalanced crossed, 600 rows    halperin b .4966102 se .0427784
                                          cimmino  b .4966102 se .0427784   IDENTICAL

-- because both projections converge to the same within-transformed data. That is why the implementation
accepts, validates and records the option rather than switching anything: refusing it would reject a command
Stata runs without complaint, and ignoring it silently would hide that no decision was made.

FOR A SINGLE ABSORBED VARIABLE the help says the method is ignored. That case is checked before the NAME, so a
typo there is not reported as an invalid method when the option could not have mattered either way.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"x": 0.5662975, "se": 0.0349026}


def _frame(seed: int = 4401, n: int = 900) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    groups1 = rng.integers(0, 30, n)
    groups2 = rng.integers(0, 30, n)
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x": x, "g1": groups1, "g2": groups2})


def _fit(**kwargs):
    return ws.Areg.from_formula("y ~ x", _frame(), absorb=["g1", "g2"], **kwargs).fit()


def _slope(fitted) -> tuple[float, float]:
    names = [str(name) for name in fitted.param_names]
    index = names.index("x")
    return (
        float(np.asarray(fitted.params, dtype=float)[index]),
        float(np.asarray(fitted.bse, dtype=float)[index]),
    )


def test_halperin_is_accepted() -> None:
    """THE FEATURE: the sub-option was not a parameter before."""

    assert _fit(method="halperin") is not None


def test_cimmino_is_accepted() -> None:
    assert _fit(method="cimmino") is not None


def test_the_default_matches_stata() -> None:
    """The default IS halperin, so the no-argument fit must reproduce Stata's default numbers."""

    slope, error = _slope(_fit())
    assert slope == pytest.approx(STATA["x"], abs=1e-6)
    assert error == pytest.approx(STATA["se"], abs=1e-6)


def test_the_two_methods_agree_with_stata_and_each_other() -> None:
    """THE MEASUREMENT THAT DEFINES THE IMPLEMENTATION. Concatenated so the failure message names all six
    numbers -- a tolerance per-pair would hide which one drifted."""

    halperin = _slope(_fit(method="halperin"))
    cimmino = _slope(_fit(method="cimmino"))
    np.testing.assert_allclose(
        np.array([halperin[0], halperin[1], cimmino[0], cimmino[1]]),
        np.array([STATA["x"], STATA["se"], STATA["x"], STATA["se"]]),
        atol=1e-6,
    )
    np.testing.assert_allclose(halperin, cimmino, rtol=1e-12)


def test_the_method_is_checked_before_it_can_be_ignored() -> None:
    """A typo must not be silently accepted just because the option happens not to change the answer."""

    with pytest.raises(ValueError, match="halperin or cimmino"):
        _fit(method="somethingelse")


def test_a_single_absorbed_variable_ignores_the_method() -> None:
    """`areg.sthlp:194` says the method is ignored when only one variable is absorbed, so a typo there is not
    an invalid method -- it is an option that could not have mattered. Accepted, and the fit still runs."""

    frame = _frame()
    fitted = ws.Areg.from_formula(
        "y ~ x", frame, absorb="g1", method="anything"
    ).fit()
    assert fitted is not None


def test_the_option_does_not_move_the_standard_error_either() -> None:
    """A separate assertion from the coefficient, because a variant that changed only the SE would be a
    variance bug rather than an estimator bug -- and this project has met both."""

    _, default_error = _slope(_fit())
    for method in ("halperin", "cimmino"):
        _, error = _slope(_fit(method=method))
        assert error == pytest.approx(default_error, rel=1e-12), method
