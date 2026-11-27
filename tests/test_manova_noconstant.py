"""``manova ..., noconstant``: drops one intercept per equation, which shifts rank, k and df_r.

Audit 7.15 listed noconstant and dropemptycells as missing.

MEASURED on StataNow 19.5 (120 rows, 3 groups, two responses ``y1 y2``):

    manova y1 y2 = g                 e(rank) 6   e(df_r) 117   e(N) 120   e(df_m) 2
    manova y1 y2 = g, noconstant     e(rank) 4   e(df_r) 118   e(N) 120   e(df_m) 2

SO THE OPTION IS NOT COSMETIC: rank and k fall by two (one intercept per equation) and df_r rises by one. The +1 rather
than +2 is the part worth recording -- removing the per-equation intercept frees ONE degree of freedom in the pooled
multivariate test, not one per equation, even though two coefficients disappear from `e(rank)`.

A FIRST ATTEMPT GOT df_r WRONG BY ADDING n_equations (119 against 118); keeping the two counts separate in the code is
what makes the distinction visible.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame(seed: int = 4401, n: int = 120) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    g = np.repeat([1.0, 2.0, 3.0], n // 3)
    y1 = 1.0 + 0.5 * (g == 2) + rng.normal(size=n)
    y2 = 2.0 - 0.3 * (g == 3) + rng.normal(size=n)
    return pd.DataFrame({"y1": y1, "y2": y2, "g": g})


def _fit(**kwargs):
    return ws.Manova.from_formula("y1 y2 = g", _frame(), **kwargs).fit()


def test_the_option_is_accepted() -> None:
    """THE FEATURE: the signature had no noconstant."""

    assert _fit(noconstant=True) is not None


def test_rank_matches_stata() -> None:
    """MEASURED: 4 with noconstant against 6 without -- one intercept per equation."""

    assert float(_fit(noconstant=True).e["rank"]) == 4.0
    assert float(_fit().e["rank"]) == 6.0


def test_k_matches_rank() -> None:
    assert float(_fit(noconstant=True).e["k"]) == 4.0


def test_df_r_matches_stata() -> None:
    """MEASURED: 118, i.e. +1 and NOT +2 -- the pooled test loses one degree of freedom, not one per equation."""

    assert float(_fit(noconstant=True).e["df_r"]) == 118.0
    assert float(_fit().e["df_r"]) == 117.0


def test_df_r_grows_by_exactly_one_not_per_equation() -> None:
    """THE ASSERTION THAT CATCHES MY FIRST MISTAKE: I added n_equations and got 119."""

    plain = float(_fit().e["df_r"])
    constrained = float(_fit(noconstant=True).e["df_r"])
    assert constrained - plain == pytest.approx(1.0)


def test_the_other_scalars_are_unchanged() -> None:
    """N and df_m do not depend on the intercept: MEASURED 120 and 2 either way."""

    plain = _fit()
    constrained = _fit(noconstant=True)
    assert float(constrained.e["N"]) == float(plain.e["N"]) == 120.0
    assert float(constrained.e["df_m"]) == float(plain.e["df_m"]) == 2.0


def test_the_default_is_unchanged() -> None:
    """No flag means the plain fit, byte for byte."""

    assert float(_fit().e["rank"]) == 6.0
    assert float(_fit().e["df_r"]) == 117.0


def test_the_multivariate_statistic_still_computes() -> None:
    """A rank bookkeeping change must not break the Wilks/Rao path."""

    result = _fit(noconstant=True)
    assert np.isfinite(float(result.wilks_lambda))
    assert np.isfinite(float(result.F))
