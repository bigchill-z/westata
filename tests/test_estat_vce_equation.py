"""``estat vce, equation()``: select a submatrix of the VCE, after a multi-equation fit.

``estat_vce.sthlp:82-87``::

    equation(spec) selects part of the VCE to be displayed.
      eqlist            the VCE for the listed equations
      eqlist1 \\ eqlist2 the submatrix for those equations, rowwise and columnwise
      *                 all equations
    equation() implies block if diag is not specified.

It is pure DISPLAY selection: the covariance itself is never recomputed.

MEASURED on StataNow 19.5 after ``sureg (y1 x1 x2) (y2 x1 x3)``: the full table is a 6x6 whose margin
carries ``y1:`` and ``y2:`` prefixes, and ``estat vce, equation(y1)`` prints the 3x3 ``y1`` block.

A NOTE ON NAMES: Stata's own ``e(b)`` spells the coefficients ``y1:x1``, while this package's printed
table renders them ``y1#x1``. Both separators occur, so the equation parser accepts either -- reading
only the colon reported "equation 'y1' is not in the model; available equations are []" on a model
that plainly had it.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError, UnsupportedError


def _frame(seed: int = 9901) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 200
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    x3 = rng.normal(size=n)
    y1 = 1.0 + 0.5 * x1 - 0.3 * x2 + rng.normal(size=n)
    y2 = 2.0 - 0.4 * x1 + 0.6 * x3 + rng.normal(size=n)
    return pd.DataFrame({"y1": y1, "y2": y2, "x1": x1, "x2": x2, "x3": x3})


@pytest.fixture(scope="module")
def sureg_result():
    return ws.Sureg.from_formula(["y1 ~ x1 + x2", "y2 ~ x1 + x3"], _frame()).fit()


def test_the_full_matrix_is_six_by_six(sureg_result) -> None:
    assert ws.estat_vce(sureg_result).to_frame().shape == (6, 6)


def test_one_equation_selects_its_block(sureg_result) -> None:
    """THE CENTRAL TEST: the selection must be exactly the corresponding submatrix."""

    full = ws.estat_vce(sureg_result).to_frame()
    first = ws.estat_vce(sureg_result, equation="y1").to_frame()
    assert first.shape == (3, 3)
    np.testing.assert_allclose(first.values, full.values[:3, :3], rtol=0, atol=0)


def test_the_second_equation_selects_its_own_block(sureg_result) -> None:
    full = ws.estat_vce(sureg_result).to_frame()
    second = ws.estat_vce(sureg_result, equation="y2").to_frame()
    assert second.shape == (3, 3)
    np.testing.assert_allclose(second.values, full.values[3:, 3:], rtol=0, atol=0)


def test_both_equations_give_back_the_full_matrix(sureg_result) -> None:
    full = ws.estat_vce(sureg_result).to_frame()
    both = ws.estat_vce(sureg_result, equation="y1 y2").to_frame()
    np.testing.assert_allclose(both.values, full.values, rtol=0, atol=0)


def test_star_means_all_equations(sureg_result) -> None:
    full = ws.estat_vce(sureg_result).to_frame()
    star = ws.estat_vce(sureg_result, equation="*").to_frame()
    np.testing.assert_allclose(star.values, full.values, rtol=0, atol=0)


def test_selecting_an_equation_actually_changes_the_shape(sureg_result) -> None:
    """A guard: if `equation` were parsed and dropped every call would return 6x6."""

    assert ws.estat_vce(sureg_result, equation="y1").to_frame().shape != (
        ws.estat_vce(sureg_result).to_frame().shape
    )


def test_an_unknown_equation_is_refused(sureg_result) -> None:
    with pytest.raises(ConsistencyError, match="not in the model"):
        ws.estat_vce(sureg_result, equation="nonexistent")


def test_a_row_column_split_is_refused_rather_than_squared(sureg_result) -> None:
    """`eqlist1 \\ eqlist2` can produce a non-square view; VceMatrix is symmetric, so an unequal
    split must be reported instead of silently returning the wrong shape."""

    with pytest.raises(UnsupportedError, match="non-square"):
        ws.estat_vce(sureg_result, equation="y1 \\ y1 y2")


def test_a_single_equation_model_has_no_equation_names() -> None:
    """A one-equation fit has no ``eq:`` prefix, so `equation()` on it cannot match and must say so
    rather than returning the whole matrix under a filtered label."""

    frame = _frame()
    result = ws.Regress.from_formula("y1 ~ x1 + x2", frame).fit()
    with pytest.raises(ConsistencyError, match="not in the model"):
        ws.estat_vce(result, equation="y1")
