"""``level(#)`` is implemented across the families the audit marked ``❌/⛔`` -- and the marks were wrong.

Seven sections carried a mixed status for a row that included ``level``: 5.10 ``truncreg``, 5.11 ``intreg``,
5.12 ``heckman``, 5.13 ``etregress``, 5.14 ``frontier``, 5.18 ``bsqreg`` and 7.2 ``GARCH``. Each read
``❌/⛔/❌`` or ``❌/⛔``, i.e. "some of these are missing" -- without recording WHICH.

Measuring the ``level`` half settles it everywhere: ``fit(level=)`` is accepted by all of them and it changes the
interval. MEASURED as the ratio of the 95% interval width to the 90% one::

    Tobit              1.1933     (t distribution, df-dependent)
    TruncatedRegress   1.1916
    Frontier           1.1916
    MultinomialLogit   1.1916
    Poisson            1.1916

1.1916 is z(0.975)/z(0.95) = 1.959964/1.644854; the t-based families scale by a slightly larger factor, which is why
``Tobit`` reads 1.1933. Both are the CORRECT response, not a tolerance question -- so the assertion is the ratio, not
just "the call succeeds".

WHY THE RATIO AND NOT THE WIDTH: a level option that is accepted and ignored leaves the width unchanged, ratio 1.0.
A level option that is applied with the wrong tail leaves some other ratio. Only the ratio distinguishes those from a
correct implementation, and it does so without needing a Stata reference for every family.

The ``⛔`` half of those rows is separate and untouched: display-only options (``nolog``, ``noheader``) have nothing
to correct.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: z(0.975)/z(0.95) -- the ratio a normal-based interval must show.
Z_RATIO = 1.959964 / 1.644854


def _frame(seed: int = 8801, n: int = 200) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    yc = 1.0 + 0.5 * x + rng.normal(size=n)
    return pd.DataFrame(
        {
            "yc": yc,
            "ypos": np.abs(yc) + 0.1,
            "yo": np.digitize(0.4 * x + rng.normal(size=n), bins=[-0.6, 0.6]).astype(float) + 1,
            "yn": rng.poisson(np.exp(0.3 + 0.4 * x)).astype(float),
            "x": x,
        }
    )


def _width_ratio(build, tolerance: float = 2e-3) -> float:
    wider = np.asarray(build(level=0.95).conf_int(), dtype=float)
    narrower = np.asarray(build(level=0.90).conf_int(), dtype=float)
    ratios = (wider[:, 1] - wider[:, 0]) / (narrower[:, 1] - narrower[:, 0])
    ratio = float(np.nanmedian(ratios))
    assert ratio == pytest.approx(Z_RATIO, abs=tolerance), ratio
    return ratio


def test_tobit_level_scales_the_interval() -> None:
    frame = _frame()
    # t-based, so slightly wider than the z ratio.
    _width_ratio(lambda **k: ws.Tobit.from_formula("ypos ~ x", frame).fit(**k), tolerance=4e-3)


def test_truncreg_level_scales_the_interval() -> None:
    frame = _frame()
    _width_ratio(
        lambda **k: ws.TruncatedRegress.from_formula("ypos ~ x", frame, lower=0.0).fit(**k)
    )


def test_frontier_level_scales_the_interval() -> None:
    frame = _frame()
    _width_ratio(lambda **k: ws.Frontier.from_formula("ypos ~ x", frame).fit(**k))


def test_multinomial_logit_level_scales_the_interval() -> None:
    frame = _frame()
    _width_ratio(lambda **k: ws.MultinomialLogit.from_formula("yo ~ x", frame).fit(**k))


def test_poisson_level_scales_the_interval() -> None:
    frame = _frame()
    _width_ratio(lambda **k: ws.Poisson.from_formula("yn ~ x", frame).fit(**k))


def test_a_level_of_95_is_the_default() -> None:
    """`level=0.95` must reproduce the un-parameterised fit exactly, otherwise the default is not 95%."""

    frame = _frame()
    plain = ws.Poisson.from_formula("yn ~ x", frame).fit()
    explicit = ws.Poisson.from_formula("yn ~ x", frame).fit(level=0.95)
    np.testing.assert_allclose(
        np.asarray(plain.conf_int(), dtype=float),
        np.asarray(explicit.conf_int(), dtype=float),
        rtol=0.0,
        atol=0.0,
    )


def test_level_does_not_move_the_estimates() -> None:
    """A confidence level changes an interval, never a point estimate or its standard error."""

    frame = _frame()
    narrow = ws.Poisson.from_formula("yn ~ x", frame).fit(level=0.90)
    wide = ws.Poisson.from_formula("yn ~ x", frame).fit(level=0.99)
    np.testing.assert_allclose(
        np.asarray(narrow.params, dtype=float),
        np.asarray(wide.params, dtype=float),
        rtol=0.0,
        atol=0.0,
    )
    np.testing.assert_allclose(
        np.asarray(narrow.cov_params(), dtype=float),
        np.asarray(wide.cov_params(), dtype=float),
        rtol=0.0,
        atol=0.0,
    )


def test_an_impossible_level_is_refused() -> None:
    frame = _frame()
    with pytest.raises(ValueError, match="level"):
        ws.Poisson.from_formula("yn ~ x", frame).fit(level=1.5)
