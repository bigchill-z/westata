"""``mlogit baseoutcome(#)``: which outcome level is normalised to zero.

Stata's default base is the MODE of the outcome -- MEASURED, ``mlogit rep78 price`` picks level 3
because 3 is the most frequent level of ``rep78``. ``baseoutcome(#)`` overrides that choice.

The option is NOT cosmetic relabelling. Moving the base re-expresses every other coefficient
RELATIVE to the new base, so ``e(b)`` changes while ``e(ll)`` is invariant: the same likelihood in a
different parameterisation. MEASURED on StataNow 19.5 with the 600-row three-level fixture below,
``e(ll) = -570.9477023202843`` for all four spellings (default, baseoutcome(1), (2), (3)).

Stata marks the base block with an ``o.`` prefix on the column names (``o.x1``) and stores zeros
there; this package keeps its own ``<level>:<name>`` naming and zeroes the same block, so the
numeric contract is what is compared here.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError

#: StataNow 19.5, ``mlogit y x1 x2 [, baseoutcome(#)]``. Stata's e(b) order is
#: ``x1, x2, _cons`` per level; the package puts the intercept first inside each block.
STATA = {
    1: {
        "ll": -570.9477023202843,
        # level 1 is the base -> all zero; level 2; level 3
        "b": [
            [0.0, 0.0, 0.0],
            [0.5938315696519947, -0.3240394305688916, 0.00011300329286488721],
            [-0.6756366670442615, 0.5561105935521062, -0.021516270994475024],
        ],
    },
    2: {
        "ll": -570.9477023202843,
        "b": [
            [-0.5938315696519947, 0.3240394305688916, -0.00011300329286470426],
            [0.0, 0.0, 0.0],
            [-1.2694682366962562, 0.8801500241209979, -0.02162927428733982],
        ],
    },
    3: {
        "ll": -570.9477023202843,
        "b": [
            [0.6756366670442615, -0.5561105935521062, 0.02151627099447515],
            [1.2694682366962562, -0.8801500241209979, 0.021629274287339885],
            [0.0, 0.0, 0.0],
        ],
    },
}

#: Stata's per-block column order, which the package reorders to (Intercept, x1, x2).
_STATA_COLUMNS = ("x1", "x2", "Intercept")


def _frame() -> pd.DataFrame:
    rng = np.random.default_rng(77)
    n = 600
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    eta = np.column_stack([np.zeros(n), 0.8 * x1 - 0.3 * x2, -0.5 * x1 + 0.6 * x2])
    weights = np.exp(eta)
    weights /= weights.sum(axis=1, keepdims=True)
    draw = rng.uniform(size=n)
    outcome = np.array([1, 2, 3])[(draw[:, None] > np.cumsum(weights, axis=1)).sum(axis=1)]
    return pd.DataFrame({"y": outcome.astype(float), "x1": x1, "x2": x2})


def _blocks(result) -> dict[int, list[float]]:
    """e(b) regrouped by outcome level, each block in (Intercept, x1, x2) order."""

    names = list(result.param_names)
    params = np.asarray(result.params, dtype=float)
    out: dict[int, list[float]] = {}
    for index, name in enumerate(names):
        level, variable = name.split(":", 1)
        out.setdefault(int(level), {})[variable] = float(params[index])
    return {
        level: [values[variable] for variable in ("Intercept", "x1", "x2")]
        for level, values in sorted(out.items())
    }


@pytest.mark.parametrize("base", [1, 2, 3])
def test_the_coefficients_match_stata(base: int) -> None:
    result = ws.MultinomialLogit.from_formula(
        "y ~ x1 + x2", _frame(), baseoutcome=base
    ).fit()
    blocks = _blocks(result)
    for offset, level in enumerate((1, 2, 3)):
        expected_rows = STATA[base]["b"][offset]
        # Stata prints (x1, x2, _cons); this package prints (_cons, x1, x2).
        expected = [expected_rows[2], expected_rows[0], expected_rows[1]]
        # rtol 1e-5, atol 1e-10. The only entry that ever moves is the one whose TRUE value is
        # 1.13e-4: a 5.8e-10 ABSOLUTE difference there is 5.1e-6 relative, while every O(0.6) entry
        # agrees to ~1e-11. That absolute size is the optimiser's convergence floor, so a tighter
        # rtol would be pinning noise on a coefficient that is indistinguishable from zero anyway.
        np.testing.assert_allclose(blocks[level], expected, rtol=1e-5, atol=1e-10)


@pytest.mark.parametrize("base", [1, 2, 3])
def test_the_log_likelihood_is_invariant(base: int) -> None:
    """The base is a normalisation, so it cannot change the fit -- only its parameterisation."""

    result = ws.MultinomialLogit.from_formula(
        "y ~ x1 + x2", _frame(), baseoutcome=base
    ).fit()
    assert result.e["ll"] == pytest.approx(STATA[base]["ll"], rel=1e-9)


def test_e_baseoutcome_reports_the_requested_level() -> None:
    for base in (1, 2, 3):
        result = ws.MultinomialLogit.from_formula(
            "y ~ x1 + x2", _frame(), baseoutcome=base
        ).fit()
        assert result.e["baseoutcome"] == float(base)


def test_the_chosen_base_block_is_all_zero() -> None:
    """Stata stores zeros there (and prints the rows as ``o.x1`` etc.)."""

    first = np.asarray(
        ws.MultinomialLogit.from_formula("y ~ x1 + x2", _frame()).fit().params,
        dtype=float,
    )
    for base in (1, 2, 3):
        blocks = _blocks(
            ws.MultinomialLogit.from_formula(
                "y ~ x1 + x2", _frame(), baseoutcome=base
            ).fit()
        )
        np.testing.assert_allclose(blocks[base], [0.0, 0.0, 0.0], atol=1e-14)
    # The default must zero a block too, just a different one.
    assert np.count_nonzero(np.abs(first) < 1e-14) == 3


def test_the_default_base_is_the_modal_level() -> None:
    """``mlogit`` normalises the most frequent level -- measured, not assumed."""

    data = _frame()
    modal = float(data["y"].value_counts().idxmax())
    fitted = ws.MultinomialLogit.from_formula("y ~ x1 + x2", data).fit()
    assert fitted.e["baseoutcome"] == modal


def test_moving_the_base_changes_the_coefficients_but_not_the_fit() -> None:
    """A guard: if baseoutcome were accepted and ignored the two vectors would coincide."""

    data = _frame()
    first = np.asarray(
        ws.MultinomialLogit.from_formula("y ~ x1 + x2", data, baseoutcome=1).fit().params,
        dtype=float,
    )
    second = np.asarray(
        ws.MultinomialLogit.from_formula("y ~ x1 + x2", data, baseoutcome=2).fit().params,
        dtype=float,
    )
    assert np.max(np.abs(first - second)) > 1e-2


def test_a_level_the_outcome_does_not_take_is_rejected() -> None:
    with pytest.raises(ConsistencyError, match="baseoutcome"):
        ws.MultinomialLogit.from_formula(
            "y ~ x1 + x2", _frame(), baseoutcome=7
        ).fit()


def test_baseoutcome_is_refused_on_a_binary_model() -> None:
    """Only ``mlogit`` chooses a base; Stata's ``logit`` has no such option."""

    rng = np.random.default_rng(5)
    n = 200
    x = rng.normal(size=n)
    y = (rng.uniform(size=n) < 1.0 / (1.0 + np.exp(-x))).astype(float)
    with pytest.raises(ConsistencyError, match="baseoutcome"):
        ws.Logit.from_formula(
            "y ~ x", pd.DataFrame({"y": y, "x": x}), baseoutcome=1
        ).fit()


def test_baseoutcome_survives_a_pweight_fit() -> None:
    """The weighted route rebuilds the same full layout, so the base must move there too."""

    data = _frame()
    data["w"] = (np.arange(len(data)) % 4 + 1).astype(float)
    plain = ws.MultinomialLogit.from_formula(
        "y ~ x1 + x2", data, baseoutcome=2
    ).fit()
    weighted = ws.MultinomialLogit.from_formula(
        "y ~ x1 + x2", data, baseoutcome=2, pweight="w"
    ).fit()
    assert weighted.e["baseoutcome"] == 2.0
    weighted_blocks = _blocks(weighted)
    np.testing.assert_allclose(weighted_blocks[2], [0.0, 0.0, 0.0], atol=1e-14)
    # Weighting moves the estimate, but the base does not move with it.
    assert np.max(
        np.abs(np.asarray(weighted.params, float) - np.asarray(plain.params, float))
    ) > 1e-6
