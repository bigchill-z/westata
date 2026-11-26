"""``sureg (y1 y3 x1) (y2 x2)``: the trailing names in a dependent block are REGRESSORS, not extra responses.

Audit 4.7 recorded "每方程多因变量" as missing.

THE FIRST READING WAS WRONG AND THE MEASUREMENT CORRECTED IT. A dependent block of ``y1 y3`` looks like two responses
sharing one design, and round 165 implemented it that way -- six parameters where Stata reports five. Measuring
``e(k_eq)`` and ``e(k)`` settled it: **k_eq = 2 and k = 5**, so there are exactly two equations.

MEASURED on StataNow 19.5 (200 rows)::

    sureg (y1 y3 x1) (y2 x2)
        y1:y3      .03072926
        y1:x1      .47355881
        y1:_cons    1.0360434
        y2:x2      -.20212076
        y2:_cons    2.0137074

Ordinary least squares of ``y1`` on ``(x1, const, y3)`` gives ``[.48590979, 1.03564246, .03119579]`` -- the SAME
VARIABLES with slightly different values, which is the signature of SUR re-estimating them jointly rather than a
different model. So ``y1 y3 x1`` means ``regress y1 = x1 + y3``.

OURS: .4735588 / .0307293 / 1.0360434 / -.2021208 / 2.0137074 -- every number matching. The storage ORDER differs
(Stata lists ``y3`` before ``x1``), so the tests look coefficients up BY NAME, which is the contract that matters for a
caller and the one that has caught positional slips repeatedly in this project.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {
    "y1:x1": 0.47355881,
    "y1:y3": 0.03072926,
    "y1:_cons": 1.0360434,
    "y2:x2": -0.20212076,
    "y2:_cons": 2.0137074,
}


def _frame(seed: int = 4401, n: int = 200) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    y1 = 1.0 + 0.5 * x1 + rng.normal(size=n)
    y2 = 2.0 - 0.3 * x2 + rng.normal(size=n)
    y3 = 0.5 + 0.2 * x1 + rng.normal(size=n)
    return pd.DataFrame({"y1": y1, "y2": y2, "y3": y3, "x1": x1, "x2": x2})


def _fit(equations):
    return ws.SeeminglyUnrelatedRegress.from_formula(equations, _frame()).fit()


def _coef(fitted, name: str) -> float:
    names = [str(entry) for entry in fitted.param_names]
    return float(np.asarray(fitted.params, dtype=float)[names.index(name)])


def test_the_plain_two_equation_fit_still_matches_stata() -> None:
    """The change must not disturb the ordinary case: .47975734 / -.20210909 measured in round 165."""

    fitted = _fit(["y1 ~ x1", "y2 ~ x2"])
    assert _coef(fitted, "y1:x1") == pytest.approx(0.47975734, abs=1e-7)
    assert _coef(fitted, "y2:x2") == pytest.approx(-0.20210909, abs=1e-7)


def test_a_trailing_dependent_name_is_accepted() -> None:
    """THE FEATURE: `y1 y3 ~ x1` used to raise "the left-hand side must be a plain column name"."""

    assert _fit(["y1 y3 ~ x1", "y2 ~ x2"]) is not None


def test_the_extra_name_becomes_a_regressor_coefficient() -> None:
    assert _coef(_fit(["y1 y3 ~ x1", "y2 ~ x2"]), "y1:y3") == pytest.approx(
        STATA["y1:y3"], abs=1e-7
    )


def test_the_shared_design_coefficients_match_stata() -> None:
    fitted = _fit(["y1 y3 ~ x1", "y2 ~ x2"])
    assert _coef(fitted, "y1:x1") == pytest.approx(STATA["y1:x1"], abs=1e-7)
    assert _coef(fitted, "y1:_cons") == pytest.approx(STATA["y1:_cons"], abs=1e-6)


def test_the_other_equation_matches_stata() -> None:
    fitted = _fit(["y1 y3 ~ x1", "y2 ~ x2"])
    assert _coef(fitted, "y2:x2") == pytest.approx(STATA["y2:x2"], abs=1e-7)
    assert _coef(fitted, "y2:_cons") == pytest.approx(STATA["y2:_cons"], abs=1e-6)


def test_the_parameter_count_is_five_with_two_equations() -> None:
    """THE MEASUREMENT THAT REFUTED THE FIRST READING: Stata reports k_eq = 2 and k = 5. Treating `y1 y3` as two
    responses gives SIX parameters, which is how the wrong semantics showed up."""

    fitted = _fit(["y1 y3 ~ x1", "y2 ~ x2"])
    assert len(list(fitted.param_names)) == 5


def test_the_coefficient_count_would_be_six_if_y3_were_a_second_response() -> None:
    """The alternative model, stated as a number so the distinction cannot be lost: two responses over one design
    would estimate TWO designs' worth of slopes, i.e. six parameters."""

    wrong = _fit(["y1 ~ x1", "y3 ~ x1", "y2 ~ x2"])
    assert len(list(wrong.param_names)) == 6


def test_the_extra_regressor_changes_the_shared_slope() -> None:
    """MEASURED: y1:x1 goes from .47975734 (without y3) to .47355881 (with it). A version that accepted the name and
    ignored it would leave the slope at the first value."""

    plain = _coef(_fit(["y1 ~ x1", "y2 ~ x2"]), "y1:x1")
    with_extra = _coef(_fit(["y1 y3 ~ x1", "y2 ~ x2"]), "y1:x1")
    assert abs(with_extra - plain) > 1e-3


def test_an_unknown_trailing_name_is_refused() -> None:
    with pytest.raises(Exception, match="not found"):
        _fit(["y1 nope ~ x1", "y2 ~ x2"])
