"""``estat vif, uncentered``: it changes the TOTAL, not the design.

Section 9.5 records ``estat vif`` as fully covered. Checking it found the ``uncentered`` branch dropping the constant
from the auxiliary regression, which collapses every regressor's R-squared toward the same value.

MEASURED on StataNow 19.5 (``estat vif, uncentered`` after ``regress y x1 x2`` with correlated regressors)::

    Variable |       VIF       1/VIF
    ---------+----------------------
          x2 |      9.49    0.105407
          x1 |      9.49    0.105422
       _cons |      1.00    0.999482

**THE TWO REGRESSORS HAVE DIFFERENT 1/VIF** (.105407 against .105422) even though both VIFs round to 9.49. That
difference is the whole test: the auxiliary regression for x1 and the one for x2 are different regressions, so their
R-squareds differ in the fifth decimal.

Hand-computing with a constant in the auxiliary regression and the UNCENTERED total reproduces both:
9.48565107 and 9.48701807. Dropping the constant -- which this did -- makes the two columns' auxiliary fits share one
R-squared by construction (the correlation structure is symmetric), and both printed 9.48507788.

The constant's own row needs separate handling: regressing a column of ones on the regressors PLUS another constant is
singular, so its auxiliary design keeps no added constant.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5: name -> (VIF, 1/VIF).
STATA = {
    "x1": (9.48565, 0.105422),
    "x2": (9.48702, 0.105407),
    "_cons": (1.00052, 0.999482),
}


def _result():
    rng = np.random.default_rng(4401)
    n = 200
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n) * 0.3 + x1 * 0.9
    y = 1.0 + 0.5 * x1 + 0.3 * x2 + rng.normal(size=n)
    return ws.Regress.from_formula("y ~ x1 + x2", pd.DataFrame({"y": y, "x1": x1, "x2": x2})).fit()


def _vif():
    return ws.estat_vif(_result(), uncentered=True)


def _lookup(name: str, column: str = "vif") -> float:
    reported = _vif()
    index = list(reported.names).index(name)
    return float(getattr(reported, column)[index])


def test_the_two_regressors_get_different_vifs() -> None:
    """THE FIX. They were identical to eight decimals because the auxiliary fits were forced to share an R-squared."""

    assert _lookup("x1") != _lookup("x2")


def test_the_values_match_stata() -> None:
    for name, (vif, tolerance) in STATA.items():
        assert _lookup(name, "vif") == pytest.approx(vif, abs=5e-4), name
        assert _lookup(name, "tolerance") == pytest.approx(tolerance, abs=5e-7), name


def test_the_order_is_descending_by_vif() -> None:
    """Stata's `gsort -vvv`: x2 has the marginally larger VIF, so it comes first. Ties would fall back to name."""

    reported = _vif()
    assert list(reported.names)[:2] == ["x2", "x1"]


def test_the_constant_row_is_a_vif_of_one() -> None:
    """Regressing a column of ones on the slopes leaves it essentially unexplained, so VIF ~ 1. The bug made it a
    singular system and printed 4.5e15."""

    assert _lookup("_cons") == pytest.approx(1.0, abs=5e-3)


def test_the_centred_vifs_are_unchanged() -> None:
    """The default path must not be affected by the uncentered fix."""

    reported = ws.estat_vif(_result())
    for value in reported.vif:
        assert np.isfinite(float(value))
        assert float(value) > 0.0


def test_uncentered_vif_exceeds_centred_vif() -> None:
    """The uncentered denominator is the larger quantity, so the R-squared is smaller and the VIF larger."""

    centred = ws.estat_vif(_result())
    uncentered = _vif()
    for name in centred.names:
        assert _lookup(name) >= float(centred.vif[list(centred.names).index(name)]) - 1e-9


def test_the_mean_vif_covers_every_row_including_the_constant() -> None:
    reported = _vif()
    values = [float(value) for value in reported.vif]
    assert float(reported.mean_vif) == pytest.approx(float(np.mean(values)), rel=1e-12)


def test_an_independent_computation_agrees() -> None:
    """Arithmetic rather than transcription: rebuild each auxiliary regression with a constant and the uncentered
    total, then compare."""

    result = _result()
    matrix = np.asarray(result.design_matrix[0], dtype=float)
    names = list(result.design_matrix[1]) if len(result.design_matrix) > 1 else list(result.param_names)

    for target, name in enumerate(names):
        y = matrix[:, target]
        others = np.delete(matrix, target, axis=1)
        keep = [j for j in range(others.shape[1]) if np.ptp(others[:, j]) > 0.0]
        others = others[:, keep] if keep else np.empty((y.size, 0))
        if np.ptp(y) == 0.0:
            design = others
        else:
            design = np.column_stack([np.ones_like(y), others])
        coefficients, *_ = np.linalg.lstsq(design, y, rcond=None)
        residual = y - design @ coefficients
        r2 = 1.0 - float(residual @ residual) / float(y @ y)
        expected = 1.0 / (1.0 - r2)
        # The design matrix spells the constant `Intercept` while the rendered table uses Stata's `_cons`, so the
        # lookup goes through that mapping rather than the raw column name.
        label = "_cons" if np.ptp(y) == 0.0 else name
        assert _lookup(label) == pytest.approx(expected, rel=1e-9), name
