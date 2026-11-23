"""``xttobit ..., tobit``: the likelihood-ratio test of the panel fit against the pooled tobit model.

``xttobit.sthlp:155-156``: "``tobit`` specifies that a likelihood-ratio test comparing the random-effects
model with the pooled (tobit) model be included in the output."

MEASURED on StataNow 19.5 (25 panels x 6 periods, censored below at -0.5)::

    xttobit y x, ll(-0.5)   e(ll) -135.85402
    tobit    y x, ll(-0.5)  e(ll) -168.60560466045337
    printed by `xttobit ..., tobit`:
        LR test of sigma_u=0: chibar2(01) = 65.50    Prob >= chibar2 = 0.000

``2 * (-135.85402 + 168.60560466) = 65.503169``, so the statistic is the plain LR difference and our value
(65.503174) reproduces the printed 65.50.

TWO THINGS THAT ARE EASY TO GET WRONG, both pinned below:

* the comparison fit is the pooled tobit WITH the covariates. ``e(ll_0)`` on the panel result is something
  else entirely -- an intercept-only RE likelihood, -220.52 on this fixture -- and using it would give
  169.33 instead of 65.50.
* ``chibar2(01)`` is a BOUNDARY test: the null ``sigma_u = 0`` sits on the edge of ``sigma_u >= 0``, so the
  tail is HALVED. The same convention as ``zinb ..., zip`` in round 107. On this fixture both conventions
  print 0.000, so the halving is asserted against the ordinary tail rather than against Stata's rounded
  table.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5.
STATA_LL_RE = -135.85402
STATA_LL_POOLED = -168.60560466045337
STATA_STATISTIC = 65.50
#: The panel result's own `e(ll_0)`, which is NOT the comparison fit.
OUR_LL0 = -220.51739662


def _frame(seed: int = 6611) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    panels, periods = 25, 6
    entity = np.repeat(np.arange(panels), periods)
    time = np.tile(np.arange(1, periods + 1), panels)
    x = rng.normal(size=entity.size)
    effect = np.repeat(rng.normal(size=panels), periods) * 0.6
    latent = 1.0 + 0.8 * x + effect + rng.normal(size=entity.size) * 0.5
    y = np.clip(latent, -0.5, None)
    return pd.DataFrame({"y": y, "x": x, "e": entity, "t": time})


def _model():
    return ws.PanelTobit.from_formula(
        "y ~ x", _frame(), entity="e", time="t", lower=-0.5
    )


@pytest.fixture(scope="module")
def tobit_result():
    return _model().fit(tobit=True)


def test_the_panel_log_likelihood_matches_stata(tobit_result) -> None:
    assert float(tobit_result.llf) == pytest.approx(STATA_LL_RE, rel=1e-7)


def test_the_comparison_log_likelihood_matches_stata(tobit_result) -> None:
    """The comparison fit carries the covariates; this is the pooled tobit, not an intercept-only model."""

    assert float(tobit_result.tobit_ll) == pytest.approx(STATA_LL_POOLED, rel=1e-9)
    assert float(tobit_result.e["ll_cp"]) == pytest.approx(STATA_LL_POOLED, rel=1e-9)


def test_the_statistic_matches_stata(tobit_result) -> None:
    assert float(tobit_result.tobit_statistic) == pytest.approx(
        STATA_STATISTIC, rel=1e-4
    )


def test_the_statistic_is_not_built_from_the_panel_ll0(tobit_result) -> None:
    """THE TRAP: using the panel result's own `e(ll_0)` gives 169.33, not 65.50.

    That quantity is an intercept-only RE likelihood, a different model from the pooled tobit the option
    names. Asserting the DIFFERENCE between the two candidate statistics keeps them from being confused.
    """

    wrong = 2.0 * (float(tobit_result.llf) - OUR_LL0)
    assert abs(wrong - float(tobit_result.tobit_statistic)) > 50.0
    assert abs(wrong - 169.33) < 1.0


def test_the_p_value_is_the_halved_boundary_tail(tobit_result) -> None:
    """`chibar2(01)` halves the ordinary chi-square(1) tail, as for `zinb ..., zip`."""

    from scipy.stats import chi2

    statistic = float(tobit_result.tobit_statistic)
    ordinary = float(chi2.sf(statistic, 1))
    assert float(tobit_result.tobit_pvalue) == pytest.approx(ordinary / 2.0, rel=1e-12)


def test_the_test_is_not_attached_unless_requested() -> None:
    """A guard: if `tobit` were always computed the plain fit would carry the attributes too."""

    assert not hasattr(_model().fit(), "tobit_statistic")


def test_the_panel_fit_is_unchanged_by_the_option(tobit_result) -> None:
    """`tobit` adds a test; it must not move any estimate."""

    plain = _model().fit()
    np.testing.assert_allclose(
        np.asarray(plain.params, dtype=float),
        np.asarray(tobit_result.params, dtype=float),
        rtol=1e-12,
    )
