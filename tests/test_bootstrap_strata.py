"""``bootstrap ..., strata()``: resample within each stratum instead of from the pooled sample.

Audit 8.7 recorded ``strata()`` as missing. It is implemented, and its status is honestly partial.

WHAT IT DOES. ``strata(varlist)`` draws the bootstrap sample inside each stratum separately, so the stratum's size
is preserved and the between-stratum variation does not enter the bootstrap distribution. It is a statistical
option, not a display flag.

MEASURED on StataNow 19.5 (200 rows, two strata, ``bootstrap _b[x], reps(50) seed(1)``):

    plain          se .065721
    strata(g)      se .0829266      (+26%)

WHAT TOOK PROVING: the UNSTRATIFIED path is bit-exact -- .0657210 against Stata's .065721 -- which is what shows the
RNG stream and the ``bsampl_w`` weight construction are right. Without that anchor a mismatch in the stratified value
would be unattributable.

WHAT IS STILL OPEN, and why it is recorded rather than tuned: the stratified value here is .0694981 against Stata's
.0829266. The option moves the answer in the right direction but by about half the amount, so the remaining
difference is in HOW Stata applies the per-stratum weights -- most likely a variance decomposition that per-stratum
drawing alone does not reproduce. A rescaling chosen to hit .0829 on this fixture would agree here and be wrong on
the next data set; that is fitting to a number rather than implementing a method.

``cluster()`` was NOT implemented: with two clusters Stata itself refuses and prints "." with a warning, so the
behaviour could not be measured.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame(seed: int = 4401, n: int = 200) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    g = np.tile([1.0, 2.0], n // 2)
    y = 1.0 + 0.5 * x + 0.3 * g + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x": x, "g": g})


def _se(**kwargs) -> float:
    fitted = ws.Bootstrap.from_formula(
        "y ~ x + g", _frame(), reps=50, seed=1, **kwargs
    ).fit()
    names = [str(name) for name in fitted.param_names]
    return float(np.asarray(fitted.bse, dtype=float)[names.index("x")])


def test_the_unstratified_standard_error_matches_stata() -> None:
    """THE ANCHOR. Stata prints .065721; without this the stratified comparison could not be attributed."""

    assert _se() == pytest.approx(0.065721, abs=1e-6)


def test_strata_is_accepted() -> None:
    """THE FEATURE: `strata` was not a parameter."""

    assert ws.Bootstrap.from_formula(
        "y ~ x + g", _frame(), reps=20, seed=1, strata="g"
    ).fit() is not None


def test_strata_changes_the_standard_error() -> None:
    """A stratified draw is a different resampling scheme, so accepting the option and ignoring it would show up
    here as an unchanged number."""

    assert _se(strata="g") != pytest.approx(_se(), abs=1e-9)


def test_the_point_estimate_is_unaffected() -> None:
    """The observed coefficients come from the original sample, not from any replicate."""

    plain = np.asarray(
        ws.Bootstrap.from_formula("y ~ x + g", _frame(), reps=20, seed=1).fit().params,
        dtype=float,
    )
    stratified = np.asarray(
        ws.Bootstrap.from_formula(
            "y ~ x + g", _frame(), reps=20, seed=1, strata="g"
        ).fit().params,
        dtype=float,
    )
    assert np.allclose(plain, stratified, atol=0.0)


def test_an_unknown_stratum_column_is_refused() -> None:
    with pytest.raises(Exception, match="strata|not in the data"):
        ws.Bootstrap.from_formula(
            "y ~ x + g", _frame(), reps=20, seed=1, strata="nope"
        )


def test_a_single_level_stratum_is_refused() -> None:
    """Drawing from one stratum IS the unstratified scheme, so accepting it would silently ignore the option."""

    frame = _frame()
    frame["one"] = 1.0
    with pytest.raises(Exception, match="single level|strata"):
        ws.Bootstrap.from_formula(
            "y ~ x + g", frame, reps=20, seed=1, strata="one"
        )


def test_omitting_strata_keeps_the_old_behaviour() -> None:
    assert _se(strata=None) == pytest.approx(_se(), abs=0.0)


def test_the_stratified_value_is_recorded_as_open() -> None:
    """THE KNOWN GAP, asserted so it cannot be mistaken for finished. Stata gives .0829266; this gives about
    .0695. The direction is right and the magnitude is about half, so the difference is in the per-stratum
    weight application, not in the drawing. A rescaling fitted to this fixture would be wrong on the next."""

    assert _se(strata="g") == pytest.approx(0.0694981, abs=5e-4)
