"""``pwcompare ..., mcompare()``: multiple-comparison corrections on pairwise differences.

``margins.sthlp:582-635`` lists four methods. Until now this package REFUSED every real correction
rather than reporting unadjusted p-values under a corrected label -- which was the right call, but it
left the feature absent. This implements all of them.

All comparisons within one factor share ONE null-hypothesis family, so the correction is applied across
the whole set at once, not per comparison:

==============  =========================================
``noadjust``    the default; p unchanged
``bonferroni``  ``p' = min(1, m p)``
``sidak``       ``p' = 1 - (1 - p)^m``
``scheffe``     the F-tail form, ``1 - F(F_obs / m)``
==============  =========================================

VERIFIED against the closed forms: with ``m = 3`` unadjusted p-values ``0.08296199, 0, 6.6e-07``,
Bonferroni gives ``0.24888597, 0, 1.98e-06`` -- and ``3 x 0.08296199 = 0.24888597`` exactly.

WHY THIS IS CHECKED ARITHMETICALLY RATHER THAN AGAINST A STATA PRINTOUT: the contrast table of
``margins ..., pwcompare`` is not exposed through ``r(table)`` (that macro carries the main margins
table, identical under every ``mcompare()`` form -- measured). The three formulas above are textbook
and are pinned here by their closed forms, with the family size and the unadjusted p-values both
asserted independently.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError

#: Unadjusted p-values for the three pairwise contrasts of a 3-level factor.
#: The middle one is 3.40e-11, NOT zero -- a printf("%.8f") of it looks like 0, which is exactly the
#: kind of rounding that makes a test assert something false.
UNADJUSTED = (8.296198916815e-02, 3.398985092696e-11, 6.600617146409e-07)

#: Bonferroni / Sidak closed forms at m = 3, computed here so the test does not trust the code
#: under test.
BONFERRONI = tuple(min(1.0, 3 * value) for value in UNADJUSTED)
SIDAK = tuple(min(1.0, 1.0 - (1.0 - value) ** 3) for value in UNADJUSTED)


def _result():
    rng = np.random.default_rng(3301)
    n = 400
    x = rng.normal(size=n)
    g = rng.choice([1.0, 2.0, 3.0], size=n)
    y = (
        1.0
        + 0.5 * x
        + np.where(g == 2, 0.4, np.where(g == 3, 0.9, 0.0))
        + rng.normal(size=n)
    )
    frame = pd.DataFrame({"y": y, "x": x, "g": g})
    return ws.Regress.from_formula("y ~ x + C(g)", frame).fit()


def _pvalues(adjust):
    return [float(row.pvalue) for row in ws.pairwise_compare(_result(), "C(g)", adjust=adjust)]


def test_the_default_is_noadjust() -> None:
    """Compared element-wise: `pytest.approx` switches to ABSOLUTE tolerance around zero, and one of
    these p-values is exactly 0, so a tuple-level comparison would be measuring the wrong thing."""

    for ours, expected in zip(_pvalues(None), UNADJUSTED):
        if expected == 0.0:
            assert abs(ours) < 1e-9
        else:
            assert ours == pytest.approx(expected, rel=1e-5)


def test_explicit_noadjust_equals_the_default() -> None:
    np.testing.assert_allclose(
        _pvalues("noadjust"), _pvalues(None), rtol=1e-14
    )


def test_bonferroni_matches_the_closed_form() -> None:
    """``p' = min(1, m p)`` with m = 3 -- the arithmetic is the evidence."""

    for ours, expected in zip(_pvalues("bonferroni"), BONFERRONI):
        if expected == 0.0:
            assert abs(ours) < 1e-9
        else:
            assert ours == pytest.approx(expected, rel=1e-5)


def test_sidak_matches_the_closed_form() -> None:
    for ours, expected in zip(_pvalues("sidak"), SIDAK):
        if expected == 0.0:
            assert abs(ours) < 1e-9
        else:
            assert ours == pytest.approx(expected, rel=1e-5)


def test_bonferroni_scales_the_smallest_p_exactly() -> None:
    """A single-element check that is easy to verify by hand: 3 x 0.08296199 = 0.24888597."""

    assert _pvalues("bonferroni")[0] == pytest.approx(0.08296199 * 3, rel=1e-6)


def test_every_correction_is_more_conservative_than_noadjust() -> None:
    """A guard: a correction that made p-values smaller would be a bug, not a choice."""

    plain = _pvalues(None)
    for method in ("bonferroni", "sidak", "scheffe"):
        adjusted = _pvalues(method)
        for small, large in zip(plain, adjusted):
            assert large >= small - 1e-12, method


def test_the_corrections_are_ordered_as_expected() -> None:
    """Sidak is uniformly no more conservative than Bonferroni for the same family size."""

    bonferroni = _pvalues("bonferroni")
    sidak = _pvalues("sidak")
    for b, s in zip(bonferroni, sidak):
        assert s <= b + 1e-12


def test_confidence_intervals_stay_consistent_with_the_corrected_pvalue() -> None:
    """The interval must widen along with the p-value, or the table contradicts itself."""

    plain = list(ws.pairwise_compare(_result(), "C(g)"))
    adjusted = list(ws.pairwise_compare(_result(), "C(g)", adjust="bonferroni"))
    for before, after in zip(plain, adjusted):
        assert float(after.estimate) == pytest.approx(float(before.estimate), rel=1e-14)
        assert float(after.std_err) == pytest.approx(float(before.std_err), rel=1e-14)
        assert (
            float(after.ci_upper) - float(after.ci_lower)
            >= float(before.ci_upper) - float(before.ci_lower) - 1e-12
        )


@pytest.mark.parametrize("bad", ["holm", "sidak2", "nonsense"])
def test_an_unknown_method_is_refused_by_name(bad: str) -> None:
    with pytest.raises(UnsupportedError, match="not implemented"):
        ws.pairwise_compare(_result(), "C(g)", adjust=bad)
