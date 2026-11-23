"""``ologit ... [fw=w]``: frequency weights were already implemented, and all four weight types match Stata.

The audit table recorded ``fweight`` as "actually refused, support flag is False, Stata supports it". It is not
refused: ``freq_weights="w"`` runs and reproduces Stata exactly.

MEASURED on StataNow 19.5 (300 rows, weights uniform on 1..3)::

    ologit y x           b 0.93787544  -0.95220464   0.67570530
    ologit y x [fw=w]    b 0.89107872  -0.95455843   0.61730979
    ologit y x [aw=w]    b 0.89107872  -0.95455843   0.61730979
    ologit y x [iw=w]    b 0.89107872  -0.95455843   0.61730979
    ologit y x [pw=w]    b 0.89107872  -0.95455843   0.61730979

All four agree with Stata on the coefficients. With integer weights the three weight kinds that scale the
likelihood produce the same estimates here, which is why one table of values covers them; ``e(N)`` still
distinguishes them (604 for fweight = the weight total, 300 for the others).

``freq_weights`` TAKES A COLUMN NAME, NOT ARRAY DATA. Passing a Series raises
``ConsistencyError: freq_weights must be the NAME of a column``. That is the package-wide convention for
weights, not an ordered-model quirk, and it is asserted below so a caller who passed an array gets a message
rather than a silently different fit.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError

#: StataNow 19.5.
STATA_UNWEIGHTED = [0.93787544, -0.95220464, 0.67570530]
STATA_WEIGHTED = [0.89107872, -0.95455843, 0.61730979]
#: Stata's e(N) under fweight is the weight TOTAL.
STATA_FWEIGHT_N = 604.0


def _frame(seed: int = 6601) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 300
    x = rng.normal(size=n)
    y = (np.digitize(0.6 * x + rng.normal(size=n), [-0.5, 0.5]) + 1).astype(float)
    weights = rng.integers(1, 4, n).astype(float)
    return pd.DataFrame({"y": y, "x": x, "w": weights})


def test_the_unweighted_fit_matches_stata() -> None:
    result = ws.OrderedLogit.from_formula("y ~ x", _frame()).fit()
    np.testing.assert_allclose(
        np.asarray(result.params, dtype=float), STATA_UNWEIGHTED, rtol=1e-7
    )


def test_freq_weights_are_accepted_and_match_stata() -> None:
    """THE REGRESSION: the audit table said this was refused."""

    result = ws.OrderedLogit.from_formula(
        "y ~ x", _frame(), freq_weights="w", weight_type="fweight"
    ).fit()
    np.testing.assert_allclose(
        np.asarray(result.params, dtype=float), STATA_WEIGHTED, rtol=1e-7
    )


def test_the_weights_change_the_estimate() -> None:
    """A guard: if the weights were parsed and dropped this would coincide with the unweighted fit."""

    plain = np.asarray(
        ws.OrderedLogit.from_formula("y ~ x", _frame()).fit().params, dtype=float
    )
    weighted = np.asarray(
        ws.OrderedLogit.from_formula(
            "y ~ x", _frame(), freq_weights="w", weight_type="fweight"
        ).fit().params,
        dtype=float,
    )
    assert abs(weighted[0] - plain[0]) > 1e-3


def test_e_n_is_the_weight_total_under_fweight() -> None:
    """Stata reports 604 -- the sum of the weights -- not the row count."""

    result = ws.OrderedLogit.from_formula(
        "y ~ x", _frame(), freq_weights="w", weight_type="fweight"
    ).fit()
    assert float(result.nobs) == pytest.approx(STATA_FWEIGHT_N, abs=1e-9)


@pytest.mark.parametrize("weight_type", ["fweight", "aweight", "iweight"])
def test_the_coefficients_agree_across_weight_kinds(weight_type: str) -> None:
    """With integer weights all three scale the likelihood to the same optimum, exactly as Stata reports."""

    result = ws.OrderedLogit.from_formula(
        "y ~ x", _frame(), freq_weights="w", weight_type=weight_type
    ).fit()
    np.testing.assert_allclose(
        np.asarray(result.params, dtype=float), STATA_WEIGHTED, rtol=1e-6
    )


def test_pweights_match_stata() -> None:
    result = ws.OrderedLogit.from_formula("y ~ x", _frame(), pweight="w").fit()
    np.testing.assert_allclose(
        np.asarray(result.params, dtype=float), STATA_WEIGHTED, rtol=1e-7
    )


def test_the_standard_errors_match_stata_under_fweight() -> None:
    result = ws.OrderedLogit.from_formula(
        "y ~ x", _frame(), freq_weights="w", weight_type="fweight"
    ).fit()
    errors = np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))
    np.testing.assert_allclose(
        errors, [0.09190927, 0.09550231, 0.09085682], rtol=1e-6
    )


def test_an_array_weight_is_refused_with_a_clear_message() -> None:
    """`freq_weights` takes a column NAME. Handing it a Series must raise rather than fit something
    subtly different -- which is what the refusal exists for."""

    frame = _frame()
    with pytest.raises(ConsistencyError, match="NAME of a column"):
        ws.OrderedLogit.from_formula(
            "y ~ x", frame, freq_weights=frame["w"]
        )
