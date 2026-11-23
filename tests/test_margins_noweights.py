"""``margins ..., noweights``: report the row count instead of the frequency-weighted one.

Section 9.1 lists ``noweights`` among nine options marked missing. Implementing it exposed that the DEFAULT was wrong:
this package reported the row count unconditionally, i.e. it always behaved as if ``noweights`` had been passed.

MEASURED on StataNow 19.5 (200 rows, ``[fw=w]`` with weights summing to 522)::

    regress y x [fw=w]
    margins, dydx(x)              Number of obs = 522   <- e(N), the expanded count
    margins, dydx(x) noweights    Number of obs = 200   <- the plain row count

THE ESTIMATE AND ITS STANDARD ERROR ARE IDENTICAL IN BOTH (.5536502 / .0456881). Only the reported N moves, which is
why reporting 200 by default was a quiet error rather than a visible one: the table looked entirely normal.

WHY ``result.nobs`` IS THE WRONG SOURCE: it holds the ROW count because ``StataResults`` validates the residual length
against it, while Stata's ``e(N)`` holds the weight sum for a frequency weight. Reading ``e(N)`` is what makes both
numbers available.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame(seed: int = 4401, n: int = 200) -> tuple[pd.DataFrame, np.ndarray]:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    weights = rng.integers(1, 5, size=n).astype(float)
    return pd.DataFrame({"y": y, "x": x, "w": weights}), weights


def _weighted_fit():
    frame, weights = _frame()
    return ws.Regress.from_formula(
        "y ~ x", frame, weights=weights, weight_type="fweight"
    ).fit()


def _nobs_line(text: str) -> str:
    return [line for line in text.split("\n") if "Number of obs" in line][0].split("=")[-1].strip()


def test_the_fixture_has_weights_that_shrink_on_expansion() -> None:
    """A guard: if the weights summed to the row count, the two settings would agree and every assertion here would be
    vacuous."""

    _, weights = _frame()
    result = _weighted_fit()
    assert len(weights) == 200
    assert float(result.e["N"]) == 522.0
    assert float(result.nobs) == 200.0


def test_the_default_reports_the_expanded_count() -> None:
    """THE FIX. It printed 200 -- Stata's `noweights` value -- with no flag passed."""

    assert _nobs_line(str(ws.margins(_weighted_fit(), dydx="x"))) == "522"


def test_noweights_reports_the_row_count() -> None:
    assert _nobs_line(str(ws.margins(_weighted_fit(), dydx="x", noweights=True))) == "200"


def test_noweights_is_accepted() -> None:
    """THE FEATURE: the parameter did not exist."""

    assert "dy/dx" in str(ws.margins(_weighted_fit(), dydx="x", noweights=True))


def test_the_estimate_is_unchanged_by_the_flag() -> None:
    """Only the reported N moves; the marginal effect and its error are computed on the same data either way."""

    plain = ws.margins(_weighted_fit(), dydx="x")
    stripped = ws.margins(_weighted_fit(), dydx="x", noweights=True)
    assert float(plain.estimate) == float(stripped.estimate)
    assert float(plain.std_err) == float(stripped.std_err)


def test_an_unweighted_fit_is_unaffected() -> None:
    """With no weights the two counts coincide, so the flag must be inert rather than error."""

    rng = np.random.default_rng(4401)
    x = rng.normal(size=150)
    frame = pd.DataFrame({"y": 1.0 + 0.5 * x + rng.normal(size=150), "x": x})
    result = ws.Regress.from_formula("y ~ x", frame).fit()
    plain = str(ws.margins(result, dydx="x"))
    stripped = str(ws.margins(result, dydx="x", noweights=True))
    assert _nobs_line(plain) == "150"
    assert plain == stripped


def test_an_iweight_fit_also_reports_the_weight_sum() -> None:
    """MY FIRST VERSION OF THIS TEST ASSERTED THE ROW COUNT, and it was wrong. MEASURED on StataNow 19.5 (150 rows,
    weights 1..4 summing to 368): `regress y x [iw=w]` stores e(N) = 368, the same as `[fw=w]`. The row-count
    behaviour I had remembered belongs to certain ML commands, not to regress -- so reading e(N) here is right and
    `noweights` is what returns 150.
    """

    frame, weights = _frame(n=150)
    result = ws.Regress.from_formula(
        "y ~ x", frame, weights=weights, weight_type="iweight"
    ).fit()
    assert _nobs_line(str(ws.margins(result, dydx="x"))) == "368"
    assert _nobs_line(str(ws.margins(result, dydx="x", noweights=True))) == "150"


def test_noweights_composes_with_nose() -> None:
    text = str(ws.margins(_weighted_fit(), dydx="x", noweights=True, nose=True))
    assert _nobs_line(text) == "200"
    assert "std. err." not in text
