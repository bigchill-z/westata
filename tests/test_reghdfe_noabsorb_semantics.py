"""``areg``'s ``absorb_test`` / ``noabsorb``, and a false claim about ``reghdfe`` that used to justify the rename.

``hdfe.py``'s ``Areg.__init__`` docstring said::

    Stata's ``areg`` has no ``noabsorb`` option at all -- the real switch in ``reghdfe``
    is ``noabsorbtest`` -- so the name promised to turn off *absorption* while actually
    turning off only the *test* of it.

The middle clause is FALSE. This file pins the three measurements that show it, and checks that the
docstring now says so.

**1. ``noabsorbtest`` does not exist.** ``grep`` over ``~/ado/plus/reghdfe.ado`` and ``reghdfe.sthlp`` finds
zero occurrences, and ``reghdfe y x, absorb(g) noabsorbtest`` returns r(198).

**2. ``reghdfe``'s ``noabsorb`` does nothing.** Its own option parser says so (``reghdfe.ado:179-181``)::

    /* Kept for backward-compatibility with reghdfe v5.9 */
    noCONstant /* report constant; enabled by default as otherwise -margins- fails */
    noAbsorb2 /* doesn't do anything; suffix it with "2" so it doesn't override absorb() */

**3. Measured.** StataNow 19.5, 400 rows, 40 groups with strong effects::

    reghdfe y x, absorb(g)              b 0.47642607  1.16642995
    reghdfe y x, absorb(g) noabsorb     b 0.47642607  1.16642995

Identical, so ``reghdfe`` offers no way to switch the absorbed-indicator test off either.

``absorb_test=`` is therefore this package's OWN extension, not a transcription. That is legitimate; what was
wrong was backing it with an option the reference does not have. The part of the old note that WAS right: Stata's
``areg`` genuinely has no ``noabsorb`` option, which is why the rename happened.

NOTE ON THE ENTRY POINT: these live on ``Areg`` (``areg``), NOT on ``RegressHighDimFixedEffects`` (``reghdfe``) --
the latter takes its fixed effects through the ``|`` block of the formula and has no ``absorb=`` argument at all.
My first draft of this file addressed the wrong class and failed with "unexpected keyword argument 'absorb'".
"""

from __future__ import annotations

import inspect

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, `reghdfe y x, absorb(g)`, order (x, _cons).
STATA_X = 0.47642607
STATA_CONS = 1.16642995


def _frame(seed: int = 2201, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    groups = np.repeat(np.arange(40), n // 40)
    x = rng.normal(size=n)
    effect = np.repeat(rng.normal(size=40) * 2.0, n // 40)
    y = 1.0 + 0.5 * x + effect + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x": x, "g": groups})


def _by_name(result) -> dict[str, float]:
    return dict(
        zip((str(n) for n in result.param_names), np.asarray(result.params, dtype=float))
    )


def test_the_docstring_no_longer_claims_noabsorbtest_exists() -> None:
    """THE FIX."""

    source = inspect.getsource(ws.Areg.__init__)
    assert "the real switch in ``reghdfe`` is ``noabsorbtest``" not in source


def test_the_docstring_records_what_reghdfe_noabsorb_actually_does() -> None:
    source = inspect.getsource(ws.Areg.__init__)
    assert "doesn't do anything" in source or "does not do anything" in source


def test_the_docstring_still_keeps_the_part_that_was_right() -> None:
    """`areg` really has no `noabsorb` -- that clause was correct and must survive the correction."""

    source = inspect.getsource(ws.Areg.__init__)
    assert "areg" in source
    assert "has no ``noabsorb``" in source or "genuinely has no" in source


def test_absorb_test_is_this_packages_own_switch() -> None:
    """It exists and it works, and no Stata option backs it -- which is what the docstring now says."""

    frame = _frame()
    with_test = ws.Areg.from_formula("y ~ x", frame, absorb="g", absorb_test=True).fit()
    without_test = ws.Areg.from_formula("y ~ x", frame, absorb="g", absorb_test=False).fit()
    np.testing.assert_allclose(
        np.asarray(with_test.params, dtype=float),
        np.asarray(without_test.params, dtype=float),
        rtol=1e-10,
    )


def test_noabsorb_maps_onto_absorb_test() -> None:
    """The deprecation shim: `noabsorb=True` means `absorb_test=False`, so the two fits coincide."""

    frame = _frame()
    by_flag = ws.Areg.from_formula("y ~ x", frame, absorb="g", absorb_test=False).fit()
    by_shim = ws.Areg.from_formula("y ~ x", frame, absorb="g", noabsorb=True).fit()
    np.testing.assert_allclose(
        np.asarray(by_flag.params, dtype=float),
        np.asarray(by_shim.params, dtype=float),
        rtol=0.0,
        atol=0.0,
    )


def test_the_absorbed_estimates_match_stata() -> None:
    frame = _frame()
    for kwargs in ({}, {"absorb_test": False}, {"noabsorb": True}):
        by_name = _by_name(ws.Areg.from_formula("y ~ x", frame, absorb="g", **kwargs).fit())
        assert by_name["x"] == pytest.approx(STATA_X, rel=1e-7)
        assert by_name["_cons"] == pytest.approx(STATA_CONS, rel=1e-7)


def test_reghdfe_absorbs_the_constant_entirely() -> None:
    """`RegressHighDimFixedEffects` reports only `x` -- the constant is inside the absorbed group effects, so
    the comparison has to allow for it rather than expecting `_cons`."""

    result = ws.RegressHighDimFixedEffects.from_formula("y ~ x | g", _frame()).fit()
    by_name = _by_name(result)
    assert by_name["x"] == pytest.approx(STATA_X, rel=1e-7)
    assert "_cons" not in by_name


def test_the_two_classes_have_different_entry_points() -> None:
    """Guards the mistake I made in the first draft: `absorb=` belongs to Areg, the `|` block to reghdfe."""

    areg_params = inspect.signature(ws.Areg.from_formula).parameters
    reghdfe_params = inspect.signature(
        ws.RegressHighDimFixedEffects.from_formula
    ).parameters
    assert "absorb" in areg_params
    assert "absorb" not in reghdfe_params
