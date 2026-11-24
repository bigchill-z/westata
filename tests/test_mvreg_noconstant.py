"""``mvreg ..., noconstant``: drop the constant from every equation.

Section 4.8 recorded ``noconstant`` as missing for ``mvreg``.

MEASURED on StataNow 19.5 (``mvreg y1 y2 = x1 x2`` on a 300-row sample)::

    plain       y1:  x1 .5956336  x2 -.0306366  _cons .9573043
                y2:  x1 .0139057  x2  .2333098  _cons 1.926396

    noconstant  y1:  x1 .5662083  x2  .0560024
                y2:  x1 -.0453072  x2  .4076547

THE SLOPES MOVE, which is the part worth pinning: dropping a constant is not merely a matter of deleting two rows from
the same fit. In a multivariate regression each equation is still OLS on its own outcome, so removing the intercept
changes that equation's slopes -- and the two equations move by different amounts.

``mvreg`` shares one right-hand side across every equation, so the flag is applied once, to the shared design, rather
than per equation.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5.
STATA_PLAIN = [0.5956336, -0.0306366, 0.9573043, 0.0139057, 0.2333098, 1.926396]
STATA_NOCONSTANT = [0.5662083, 0.0560024, -0.0453072, 0.4076547]


def _frame(seed: int = 4401, n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    y1 = 1.0 + 0.5 * x1 + rng.normal(size=n)
    y2 = 2.0 + 0.3 * x2 + rng.normal(size=n)
    return pd.DataFrame({"y1": y1, "y2": y2, "x1": x1, "x2": x2})


def _fit(**kwargs):
    return ws.MultivariateRegress.from_formula("y1 y2 = x1 x2", _frame(), **kwargs).fit()


def test_noconstant_is_accepted() -> None:
    """THE FEATURE: the parameter did not exist."""

    assert _fit(noconstant=True) is not None


def test_the_plain_fit_matches_stata() -> None:
    """The fixture guard: without it the rest could be about the wrong data."""

    params = np.asarray(_fit().params, dtype=float)
    for produced, expected in zip(params, STATA_PLAIN):
        assert produced == pytest.approx(expected, abs=5e-7)


def test_the_noconstant_fit_matches_stata() -> None:
    params = np.asarray(_fit(noconstant=True).params, dtype=float)
    for produced, expected in zip(params, STATA_NOCONSTANT):
        assert produced == pytest.approx(expected, abs=5e-7)


def test_every_constant_disappears() -> None:
    """One flag, both equations -- not just the first."""

    names = [str(name) for name in _fit(noconstant=True).param_names]
    assert not any("cons" in name for name in names)
    assert len(names) == 4


def test_the_plain_fit_keeps_both_constants() -> None:
    names = [str(name) for name in _fit().param_names]
    assert sum(1 for name in names if "cons" in name) == 2


def test_the_slopes_change_which_is_the_point() -> None:
    """Dropping a constant is not deleting two rows from the same fit -- each equation is re-estimated."""

    plain = np.asarray(_fit().params, dtype=float)
    shifted = np.asarray(_fit(noconstant=True).params, dtype=float)
    assert plain[0] != pytest.approx(shifted[0], rel=1e-6)
    assert plain[1] != pytest.approx(shifted[1], rel=1e-6)


def test_the_ordering_is_unchanged_for_the_remaining_terms() -> None:
    """The surviving coefficients must keep their equation-major order, otherwise the two fits would not line up."""

    plain = [str(name) for name in _fit().param_names if "cons" not in str(name)]
    shifted = [str(name) for name in _fit(noconstant=True).param_names]
    assert plain == shifted


def test_the_two_equations_stay_separate() -> None:
    """A per-equation flag applied to a shared design must not collapse the systems structure."""

    fitted = _fit(noconstant=True)
    names = [str(name) for name in fitted.param_names]
    assert len({name.split(":")[0] for name in names}) == 2


def test_an_independent_computation_agrees() -> None:
    """Each equation is OLS without an intercept, so the slopes can be rebuilt directly."""

    frame = _frame()
    fitted = _fit(noconstant=True)
    params = np.asarray(fitted.params, dtype=float)

    design = np.column_stack([frame["x1"], frame["x2"]])
    for position, outcome in enumerate(("y1", "y2")):
        expected, *_ = np.linalg.lstsq(design, frame[outcome].to_numpy(dtype=float), rcond=None)
        produced = params[position * 2 : position * 2 + 2]
        np.testing.assert_allclose(produced, expected, rtol=1e-6)
