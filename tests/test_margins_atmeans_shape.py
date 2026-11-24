"""``margins dydx`` under ``atmeans`` is ONE evaluation at the covariate means; ``asbalanced`` is open.

MEASURED on StataNow 19.5 (600 obs, logit y x i.g, three levels; estimated coefficients
b_x = .54448319, b_2.g = .63705416, b_3.g = .94428121, b_cons = -.46650178):

    margins, dydx(x)              .1233402
    margins, dydx(x) asbalanced   .1276616
    margins, dydx(x) atmeans      .1359833

This package reproduces the first and the third:

    plain     .12334017
    atmeans   .13598335

THE ``atmeans`` SHAPE, established here because it is easy to get wrong in a way that still looks
plausible: it is NOT the average of per-observation derivatives evaluated at x = xbar. It is a SINGLE
derivative evaluated at one point, every covariate in it at its mean:

    eta = b0 + b_x*xbar + b_2*mean(2.g) + b_3*mean(3.g)
    dydx = b_x * p(1-p)

Averaging per-observation derivatives at xbar instead gives .13078149, which misses .1359833 by 3.8% --
close enough to look like rounding, far enough to be wrong. The single-point form hits .13598335.

``asbalanced`` REMAINS OPEN and is refused with ``dydx``. Eight candidate constructions were excluded by
measurement (listed in the source); the target .1276616 sits between plain and atmeans, nearer to plain,
so no mixture of those two ends explains it either.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame(seed: int = 4401, n: int = 600) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    g = rng.choice([1, 2, 3], size=n).astype(float)
    index = -0.3 + 0.5 * (g == 2) + 0.8 * (g == 3) + 0.4 * x
    probability = 1.0 / (1.0 + np.exp(-index))
    y = (rng.random(n) < probability).astype(float)
    return pd.DataFrame({"y": y, "x": x, "g": g})


def _margins(**kwargs):
    model = ws.Logit.from_formula("y ~ x + C(g)", _frame())
    return ws.margins(model.fit(), dydx="x", **kwargs)


def test_the_plain_marginal_effect_matches_stata() -> None:
    """Stata: .1233402."""

    assert float(_margins().estimate) == pytest.approx(0.1233402, abs=5e-8)


def test_the_atmeans_marginal_effect_matches_stata() -> None:
    """Stata: .1359833. This is ONE derivative at the means, not an average."""

    assert float(_margins(atmeans=True).estimate) == pytest.approx(0.1359833, abs=5e-8)


def test_atmeans_is_not_the_average_of_per_observation_derivatives_at_the_mean() -> None:
    """THE TRAP. Averaging per-observation derivatives with x pinned at its mean gives .13078149 on
    Stata's own coefficients, which is 3.8% below the true .1359833. The assertion records that the
    single-point value is the one this package reports, so the wrong shape cannot be reintroduced
    silently."""

    single = float(_margins(atmeans=True).estimate)
    averaged_shape = 0.13078149
    assert single != pytest.approx(averaged_shape, rel=1e-4)
    assert single == pytest.approx(0.1359833, abs=5e-8)


def test_atmeans_differs_from_the_plain_average() -> None:
    """Without this, the two tests above could both pass on a constant."""

    plain = float(_margins().estimate)
    atmeans = float(_margins(atmeans=True).estimate)
    assert plain != pytest.approx(atmeans, rel=1e-4)


def test_asbalanced_with_dydx_is_refused() -> None:
    """Stata reports .1276616 here and eight candidate constructions were excluded by measurement, so
    the combination refuses rather than publishing a number that is visibly off."""

    with pytest.raises(Exception, match="asbalanced"):
        _margins(asbalanced=True)


def test_the_refusal_names_the_measured_values() -> None:
    with pytest.raises(Exception) as captured:
        _margins(asbalanced=True)
    message = str(captured.value)
    assert "0.07869194" in message
    assert "0.08070425" in message


def test_asbalanced_still_works_for_predictive_margins() -> None:
    """The option is implemented for predictions; only the marginal-EFFECT form is withheld."""

    model = ws.Logit.from_formula("y ~ x + C(g)", _frame())
    assert ws.margins(model.fit(), asbalanced=True) is not None
