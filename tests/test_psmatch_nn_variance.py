"""psmatch's variance-pass match count is now a parameter (decision 10:B).

Stata's `vce(robust, nn(#))` sets a match count for the ROBUST STANDARD ERRORS SEPARATELY from the point
estimate's `nn()`. The help file says the option "only affects the computation of the robust standard
errors". This package had it hard-coded at 2.

MEASURED on the 400-row fixture (Stata's default is nn(2), se .1017629):

    nn_variance=2   se .1046302
    nn_variance=3   se .1063853

so 2 stays the default -- raising it moves AWAY from Stata here -- and the parameter exists so a caller
can mirror a specific nn(#) themselves.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from westata.estimators.psmatch import _teffects_psmatch_impl


def _fixture():
    rng = np.random.default_rng(4401)
    n = 400
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    p = 1 / (1 + np.exp(-(0.5 * x1 + 0.3 * x2)))
    tr = (rng.uniform(size=n) < p).astype(float)
    y = 1 + 0.5 * x1 + 0.8 * tr + rng.normal(size=n)
    return y, tr, np.column_stack([x1, x2])


def test_nn_variance_defaults_to_two() -> None:
    y, tr, x = _fixture()
    default = _teffects_psmatch_impl(y, tr, x)
    explicit = _teffects_psmatch_impl(y, tr, x, nn_variance=2)

    assert float(default.se) == pytest.approx(float(explicit.se), abs=1e-12)
    assert float(default.se) == pytest.approx(0.1046302, abs=1e-6)


def test_raising_nn_variance_changes_the_standard_error() -> None:
    """If the parameter were accepted and ignored, this would pass silently with equal values."""

    y, tr, x = _fixture()
    two = _teffects_psmatch_impl(y, tr, x, nn_variance=2)
    three = _teffects_psmatch_impl(y, tr, x, nn_variance=3)

    assert float(three.se) == pytest.approx(0.1063853, abs=1e-6)
    assert abs(float(three.se) - float(two.se)) > 1e-6


def test_it_does_not_move_the_point_estimate() -> None:
    """Stata's help says the option only touches the standard errors; the estimate must not move."""

    y, tr, x = _fixture()
    two = _teffects_psmatch_impl(y, tr, x, nn_variance=2)
    three = _teffects_psmatch_impl(y, tr, x, nn_variance=3)

    assert float(two.ate) == pytest.approx(float(three.ate), abs=1e-12)
