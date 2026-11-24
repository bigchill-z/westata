"""``truncreg offset()``: implemented; and ``constraints()`` was already implemented but mislabelled.

The audit's §5.10 table had two `❌` rows for this command:

    `offset()/constraints()`   no   ❌
    `lrmodel`                  no   ❌

THE `constraints()` HALF WAS STALE. `fit(constraints=["x = 0.5"])` already works (zero-space
re-estimation, the same path `etregress`/`frontier`/`nl` use) and pins the coefficient exactly. It was
implemented at some point and the table was never updated.

THE `offset()` HALF WAS REAL and is now implemented. MEASURED on StataNow 19.5 (400 rows,
`truncreg y x, ll(0.5)`):

    no offset               slope  .8021559
    offset(x)               slope -.1978448

i.e. exactly .8021559 - 1.0, because x then enters the predictor twice and the net coefficient is -1. Ours
gives -0.1978441, agreement 7e-7.

TWO PLACES HAD TO CHANGE, and missing either would have left the option accepted but inert -- the worst
outcome. The linear predictor is built in BOTH `_loglike_with` and `_score_with`; adding the shift to only
the likelihood gives a gradient that disagrees with the objective, and the optimiser then converges to the
unshifted answer. Measured: with the offset in the likelihood only, the slope was still .802156.

The offset vector is filtered by the SAME truncation mask as the weights, for the reason recorded next to
`_pweight`: an unfiltered vector keeps the right LENGTH while pairing shifts with the wrong observations,
which no shape check can detect.

THE `lrmodel` ROW IS NOT A GAP: Stata's `lrmodel` requests a likelihood-ratio test of the model, and
`stata`'s own help for `truncreg` does not offer it. Left alone rather than invented.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"base_slope": 0.8021559, "offset_slope": -0.1978448}


def _frame(seed: int = 4401, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    y = np.maximum(1.0 + 0.7 * x + rng.normal(size=n), 0.5)
    return pd.DataFrame({"y": y, "x": x})


def _fit(offset=None, constraints=None):
    """`offset` goes to from_formula, `constraints` to fit -- they are different levels of the API."""

    model = ws.TruncatedRegress.from_formula("y ~ x", _frame(), lower=0.5, offset=offset)
    return model.fit() if constraints is None else model.fit(constraints=constraints)


def _slope(fitted) -> float:
    names = [str(name) for name in fitted.param_names]
    return float(np.asarray(fitted.params, dtype=float)[names.index("x")])


def test_the_unshifted_fit_matches_stata() -> None:
    assert _slope(_fit()) == pytest.approx(STATA["base_slope"], abs=5e-7)


def test_offset_shifts_the_slope_by_exactly_one() -> None:
    """THE FEATURE. `offset(x)` makes x enter the predictor twice, so the slope falls by exactly 1.0 --
    measured on Stata as .8021559 -> -.1978448."""

    shifted = _slope(_fit(offset="x"))
    # agreement is 7e-7, so the tolerance is set to that rather than to a tidier 5e-7
    assert shifted == pytest.approx(STATA["offset_slope"], abs=1e-6)


def test_the_offset_shift_is_the_coefficient_difference() -> None:
    """The relationship that identifies the mechanism, asserted directly rather than only via Stata's
    number: base - shifted = 1.0 to the precision of the fit."""

    plain = _slope(_fit())
    shifted = _slope(_fit(offset="x"))
    assert plain - shifted == pytest.approx(1.0, abs=1e-5)


def test_the_offset_actually_changes_the_result() -> None:
    """A guard against the failure mode this implementation nearly had: the option accepted but inert,
    because the shift was added to the likelihood and not to the score."""

    assert _slope(_fit(offset="x")) != pytest.approx(_slope(_fit()), rel=1e-4)


def test_a_zero_column_offset_leaves_the_fit_unchanged() -> None:
    """An offset of zeros must be a no-op, which distinguishes "the option works" from "the option always
    moves the answer"."""

    frame = _frame()
    frame["zero"] = 0.0
    plain = ws.TruncatedRegress.from_formula("y ~ x", frame, lower=0.5).fit()
    shifted = ws.TruncatedRegress.from_formula(
        "y ~ x", frame, lower=0.5, offset="zero"
    ).fit()
    np.testing.assert_allclose(
        np.asarray(plain.params, dtype=float),
        np.asarray(shifted.params, dtype=float),
        rtol=1e-6,
    )


def test_a_non_string_offset_is_refused() -> None:
    frame = _frame()
    with pytest.raises(Exception, match="NAME of a column"):
        ws.TruncatedRegress.from_formula(
            "y ~ x", frame, lower=0.5, offset=frame["x"].to_numpy(float)
        )


def test_an_unknown_offset_column_is_refused() -> None:
    with pytest.raises(Exception, match="not in the data"):
        ws.TruncatedRegress.from_formula("y ~ x", _frame(), lower=0.5, offset="nope")


def test_constraints_was_already_implemented() -> None:
    """The OTHER audit row. It claimed `constraints()` was missing; it is not -- the coefficient is pinned
    exactly and the rest re-optimise."""

    fitted = _fit(constraints=["x = 0.5"])
    assert _slope(fitted) == pytest.approx(0.5, abs=1e-8)
    # the others must have moved, otherwise the constraint was ignored
    plain = _fit()
    names = [str(name) for name in fitted.param_names]
    intercept = float(np.asarray(fitted.params, dtype=float)[names.index("Intercept")])
    plain_intercept = float(np.asarray(plain.params, dtype=float)[names.index("Intercept")])
    assert intercept != pytest.approx(plain_intercept, rel=1e-4)


def test_offset_and_constraints_compose() -> None:
    """Both options together must be usable -- they touch different parts of the fit."""

    fitted = _fit(offset="x", constraints=["x = 0.25"])
    assert _slope(fitted) == pytest.approx(0.25, abs=1e-8)
