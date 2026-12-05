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

import inspect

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
    assert float(default.se) == pytest.approx(0.10176293269, abs=1e-6)  # Stata: .10176293


def test_raising_nn_variance_changes_the_standard_error() -> None:
    """If the parameter were accepted and ignored, this would pass silently with equal values."""

    y, tr, x = _fixture()
    two = _teffects_psmatch_impl(y, tr, x, nn_variance=2)
    three = _teffects_psmatch_impl(y, tr, x, nn_variance=3)

    # THE VALUE MOVED when nn_variance stopped feeding only the xi^2 pass: it now also sets the
    # correction's Psi_h / Omega_h, which is what the reference scripts do (teffects_psmatch_nn3.py:
    # VAR_NEIGHBOR drives Psi_h, Psi_h(-i) and Omega_h while POINT_NEIGHBOR drives the estimate and the
    # gradient). The old 0.10356665213 was measured under the narrower reading. This synthetic fixture has
    # no Stata baseline, so the assertion pins the new behaviour rather than a captured number.
    assert float(three.se) == pytest.approx(0.10506589220, abs=1e-6)
    assert abs(float(three.se) - float(two.se)) > 1e-6


def test_it_does_not_move_the_point_estimate() -> None:
    """Stata's help says the option only touches the standard errors; the estimate must not move."""

    y, tr, x = _fixture()
    two = _teffects_psmatch_impl(y, tr, x, nn_variance=2)
    three = _teffects_psmatch_impl(y, tr, x, nn_variance=3)

    assert float(two.ate) == pytest.approx(float(three.ate), abs=1e-12)

def test_nn_variance_is_reachable_from_the_public_class() -> None:
    """IT USED TO LIVE ONLY ON THE INTERNAL FUNCTION.

    `_teffects_psmatch_impl` accepted nn_variance while `TreatmentEffectsPsmatch.__init__` did not, so the
    parameter existed and no caller could reach it. The API generator made that visible by printing the
    class signature without it.
    """

    from westata.estimators.psmatch import TreatmentEffectsPsmatch

    assert "nn_variance" in inspect.signature(TreatmentEffectsPsmatch.__init__).parameters
    assert "nn_variance" in inspect.signature(TreatmentEffectsPsmatch.from_variables).parameters


def test_the_public_class_forwards_it_to_the_variance_pass() -> None:
    """A signature that accepts the value and then drops it would pass the check above."""

    rng = np.random.default_rng(4401)
    n = 400
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    p = 1 / (1 + np.exp(-(0.5 * x1 + 0.3 * x2)))
    tr = (rng.uniform(size=n) < p).astype(float)
    y = 1 + 0.5 * x1 + 0.8 * tr + rng.normal(size=n)
    frame = pd.DataFrame({"y": y, "tr": tr, "x1": x1, "x2": x2})

    from westata.estimators.psmatch import TreatmentEffectsPsmatch

    two = TreatmentEffectsPsmatch(frame["y"], frame["tr"], frame[["x1", "x2"]], nn_variance=2).fit()
    three = TreatmentEffectsPsmatch(frame["y"], frame["tr"], frame[["x1", "x2"]], nn_variance=3).fit()

    assert abs(float(three.se) - float(two.se)) > 1e-6
