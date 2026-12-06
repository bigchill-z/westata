"""Tests for fmpval, with Stata's structural behaviour as the contract.

Measured on StataNow 19.5 (500 obs, `y = 0.3*x + rnormal()`, wlist(0.5) gammalist(0 0.1) reps(300) seed(1)):

    without fmpval:  symmetric r(pvals)[1,1]   ->  r1 = .10333333
    with fmpval:     r(pvals)[2,1]             ->  r1 = .10333333 , r2 = .09333333

The decisive property is that r1 is IDENTICAL with and without the option. That is what makes `fmpval` an
ADDITION rather than a substitution, and it is the property the tests must pin -- the numeric p-values
themselves cannot match because Stata's `permute` draws from its own generator.

Also from rdrbounds.ado:

    208-211  rdrandinf ... bernoulli(`probs') ...  -> Q[1, w_count]
    213-216  rdrandinf ... (no bernoulli) ...      -> Q[2, w_count]
    233-234  the two rows are printed as SEPARATE output lines (`numlist` then `numlistfm`)
"""

from __future__ import annotations

import numpy as np
import pytest

import westata as ws


def _null_fixture() -> tuple[np.ndarray, np.ndarray]:
    """No treatment effect, so the p-values are mid-range and the two rows can differ visibly."""
    rng = np.random.default_rng(55)
    x = rng.uniform(-1.0, 1.0, 500)
    y = 0.3 * x + rng.normal(size=500)
    return y, x


def test_fmpval_does_not_change_the_first_row() -> None:
    """Stata's r1 is identical with and without `fmpval` -- the option ADDS a row.

    This is the contract: if enabling fmpval changed `pvalues_lower`, the option would be substituting a
    different quantity rather than reporting a second one.
    """

    y, x = _null_fixture()
    without = ws.rdrbounds(y, x, window=0.5, gammas=[0.0, 0.1], reps=150, seed=1)
    with_ = ws.rdrbounds(y, x, window=0.5, gammas=[0.0, 0.1], reps=150, seed=1, fmpval=True)

    assert with_.pvalues_lower == without.pvalues_lower
    assert with_.pvalues_upper == without.pvalues_upper


def test_fmpval_reports_a_second_row_computed_without_bernoulli() -> None:
    """ado 213-216: row 2 is the same scan with `bernoulli` omitted, so it must generally differ."""

    y, x = _null_fixture()
    result = ws.rdrbounds(y, x, window=0.5, gammas=[0.0, 0.1], reps=150, seed=1, fmpval=True)

    assert result.fmpvalues_lower is not None
    assert result.fmpvalues_upper is not None
    assert len(result.fmpvalues_lower) == len(result.gammas)
    # the two rows come from different assignment mechanisms, so they should not be identical everywhere
    assert result.fmpvalues_lower != result.pvalues_lower


def test_fmpvalues_are_none_when_not_requested() -> None:
    """ado 495-498: without the option only row 1 exists."""

    y, x = _null_fixture()
    result = ws.rdrbounds(y, x, window=0.5, gammas=[0.0], reps=100, seed=1)
    assert result.fmpvalues_lower is None
    assert result.fmpvalues_upper is None


def test_fmpval_is_not_a_refusal_any_more() -> None:
    """It used to raise NotImplementedError; that would now be a lie."""

    y, x = _null_fixture()
    result = ws.rdrbounds(y, x, window=0.5, gammas=[0.0], reps=100, seed=1, fmpval=True)
    assert result is not None
    assert np.isfinite(result.pvalues_lower[0])


def test_fmpvalues_reach_to_dict_and_to_frame() -> None:
    """R1.2/R1.3: a new field must be visible through the standard exports, not only as an attribute."""

    y, x = _null_fixture()
    flagged = ws.rdrbounds(y, x, window=0.5, gammas=[0.0, 0.1], reps=100, seed=1, fmpval=True)
    plain = ws.rdrbounds(y, x, window=0.5, gammas=[0.0, 0.1], reps=100, seed=1)

    payload = flagged.to_dict()
    assert "fmpvalues_lower" in payload and "fmpvalues_upper" in payload
    assert len(payload["fmpvalues_lower"]) == 2

    frame = flagged.to_frame()
    assert "fmpvalue_lower" in frame.columns
    assert "fmpvalue_upper" in frame.columns

    # and without the option the columns must NOT appear, matching Stata's single-row output
    assert "fmpvalues_lower" not in plain.to_dict()
    assert "fmpvalue_lower" not in plain.to_frame().columns
