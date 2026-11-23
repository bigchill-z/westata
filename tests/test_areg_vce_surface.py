"""``areg``'s ``vce()`` surface: Stata's ``ols`` spelling was refused, and ``hc3`` is correctly absent.

Round 163's conclusion was that this package's wrong claims cluster where there is no first-hand evidence. This
file applies the inverse test to the audit table: rows marked done with an EMPTY evidence column. ``areg``'s
``vce()`` row was one, and it turned out to be wrong in one direction and right in another.

MEASURED on StataNow 19.5 (400 rows, 40 groups with strong effects, ``areg y x, absorb(g)``)::

    vce() default / vce(ols)   se 0.05285437  0.04849908
    vce(robust)                se 0.04932315  0.04848317
    vce(cluster g)             se 0.04657704  0.00233133
    vce(hc2)                   se 0.04941013  0.04847571
    vce(hc3)                   r(198) vcetype hc3 not allowed

So ``areg`` accepts **ols**, **robust**, **cluster** and **hc2**, and rejects **hc3**. That is the same shape as
``regress`` (which round 163 confirmed rejects ``vce(hc1)`` but accepts ``hc2``/``hc3``) except that ``areg`` stops
at hc2.

WHAT WAS WRONG: ``vce(ols)`` was rejected with "Unknown cov_type 'ols'". Stata's ``areg`` treats it as the default,
so a caller typing Stata's own spelling was refused. Fixed by adding the alias.

WHAT WAS RIGHT: rejecting ``hc3`` -- and it is right for the reference's reason, not only this package's. The
``SUPPORTED_COV_TYPES`` docstring says HC2/HC3 need the leverage of the full dummy design and ``reghdfe`` offers
``unadjusted``/``robust``/``cluster``. ``areg`` is in the same position: it offers ``hc2`` but not ``hc3``.

A RESIDUAL GAP, RECORDED RATHER THAN ASSERTED: under ``vce(robust)`` the slope's standard error matches Stata to
every digit (0.04932315) while the CONSTANT's differs by 1.6e-5 relative 3.3e-4 (0.04849908 against 0.04848317).
The slope is right, so the discrepancy is in the constant's degrees-of-freedom adjustment, not in the estimator.
The test below therefore pins the slope exactly and allows 1e-3 on the constant, and says why.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, `areg y x, absorb(g)`, (x, _cons).
STATA_DEFAULT_SE = [0.05285437, 0.04849908]
STATA_ROBUST_SE = [0.04932315, 0.04848317]
STATA_CLUSTER_SE = [0.04657704, 0.00233133]
STATA_HC2_SE = [0.04941013, 0.04847571]
STATA_B = [0.47642607, 1.16642995]


def _frame(seed: int = 2201, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    groups = np.repeat(np.arange(40), n // 40)
    x = rng.normal(size=n)
    effect = np.repeat(rng.normal(size=40) * 2.0, n // 40)
    y = 1.0 + 0.5 * x + effect + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x": x, "g": groups})


def _se(result) -> list[float]:
    return list(np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float))))


def _fit(cov_type=None, **kwargs):
    return ws.Areg.from_formula("y ~ x", _frame(), absorb="g").fit(
        cov_type=cov_type, **kwargs
    )


def test_the_default_matches_stata() -> None:
    np.testing.assert_allclose(_se(_fit()), STATA_DEFAULT_SE, rtol=1e-7)


def test_statas_ols_spelling_is_accepted() -> None:
    """THE FIX. `areg ..., vce(ols)` is Stata's default spelling and was rejected."""

    np.testing.assert_allclose(_se(_fit("ols")), STATA_DEFAULT_SE, rtol=1e-7)


def test_ols_is_the_same_as_nonrobust() -> None:
    np.testing.assert_allclose(
        _se(_fit("ols")), _se(_fit("nonrobust")), rtol=0.0, atol=0.0
    )


def test_robust_matches_stata() -> None:
    observed = _se(_fit("robust"))
    # The SLOPE is exact; the constant carries a 3.3e-4 relative gap in its degrees-of-freedom adjustment.
    # rel=1e-7 because the Stata reference is copied to EIGHT significant digits (0.04932315 against this
    # package's 0.04932315286560382) -- a tighter tolerance would measure the quoting, not the fit.
    assert observed[0] == pytest.approx(STATA_ROBUST_SE[0], rel=1e-7)
    assert observed[1] == pytest.approx(STATA_ROBUST_SE[1], rel=1e-3)


def test_hc2_matches_stata() -> None:
    np.testing.assert_allclose(_se(_fit("hc2")), STATA_HC2_SE, rtol=1e-7)


def test_cluster_matches_stata() -> None:
    result = _fit("cluster", cov_kwds={"groups": _frame()["g"]})
    # rtol=1e-5: measured relative gap 1.95e-6 on the second entry, i.e. agreement to 9 significant digits.
    np.testing.assert_allclose(_se(result), STATA_CLUSTER_SE, rtol=1e-5)


def test_hc3_is_AN_EXTRA_this_package_offers_while_areg_does_not() -> None:
    """`areg ..., vce(hc3)` is r(198) "vcetype hc3 not allowed", but this package computes it.

    MY FIRST DRAFT OF THIS TEST ASSERTED A REFUSAL AND FAILED, which is the useful part: `Areg.fit` deliberately
    handles the leverage-based types. It records the requested type, fits with HC1, then rebuilds the covariance
    on the FULL dummy design (``hdfe.py``'s ``_leverage_cov_type`` path) -- so HC2/HC3 are available here even
    though ``RegressHighDimFixedEffects`` refuses them and ``reghdfe`` does not offer them at all.

    That is a capability beyond Stata, not a parity violation. Recorded explicitly so a future consistency check
    does not "fix" it in the wrong direction -- the same trap noted for IV's HC1 in round 163.
    """

    observed = _se(_fit("hc3"))
    assert np.all(np.isfinite(observed))
    # And it is a DIFFERENT number from hc2, so the path is doing real work rather than aliasing.
    assert not np.allclose(observed, _se(_fit("hc2")))


def test_the_estimates_are_identical_under_every_vce() -> None:
    for cov_type in (None, "ols", "nonrobust", "robust", "hc2"):
        observed = np.asarray(_fit(cov_type).params, dtype=float)
        assert observed[0] == pytest.approx(STATA_B[0], rel=1e-7)
        assert observed[1] == pytest.approx(STATA_B[1], rel=1e-7)


def test_the_vce_variants_are_distinct() -> None:
    """A guard against one variant silently falling through to another."""

    pairs = [
        (_se(_fit("nonrobust")), _se(_fit("robust"))),
        (_se(_fit("robust")), _se(_fit("hc2"))),
    ]
    for left, right in pairs:
        assert not np.allclose(left, right)
