"""Rewrite the contrast E3 assertions to use the verified Stata values.

Reference (StataNow 19.5, ``regress y x i.g`` on a 3-level factor, then
``contrast r.g`` / ``contrast a.g`` / ``contrast g.g`` / ``pwcompare g``):

    contrast r.g   (1 vs 0)  0.8134023  se 0.0699776
                   (2 vs 0) -0.5222208  se 0.0705751
    contrast a.g   (0 vs 1) -0.8134023  se 0.0699776
                   (1 vs 2)  1.335623   se 0.066388
    contrast g.g   (0 vs mean) -0.0970605  se 0.0412958
                   (1 vs mean)  0.7163418  se 0.0389124
                   (2 vs mean) -0.6192813  se 0.0392705
    pwcompare g    1 vs 0  0.8134023
                   2 vs 0 -0.5222208
                   2 vs 1 -1.335623
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError


def _factor_frame(n: int = 300, seed: int = 7) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    group = rng.integers(0, 3, size=n)
    x = rng.normal(size=n)
    effect = np.array([0.0, 0.8, -0.5])[group]
    y = 1.0 + 2.0 * x + effect + rng.normal(scale=0.5, size=n)
    return pd.DataFrame({"y": y, "x": x, "g": group})


@pytest.fixture(scope="module")
def fitted():
    return ws.Regress.from_formula(
        "y ~ x + C(g, base=0)", _factor_frame()
    ).fit()


def test_contrast_reference_matches_stata(fitted):
    rows = fitted.contrast("C(g)", method="r")
    assert len(rows) == 2

    estimates = [float(row.estimate) for row in rows]
    errors = [float(row.std_err) for row in rows]
    # Stata: (1 vs 0) .8134023 se .0699776 ; (2 vs 0) -.5222208 se .0705751
    np.testing.assert_allclose(estimates, [0.8134023, -0.5222208], rtol=2e-7)
    np.testing.assert_allclose(errors, [0.0699776, 0.0705751], rtol=2e-6)


def test_contrast_adjacent_matches_stata_and_has_the_opposite_sign(fitted):
    rows = fitted.contrast("C(g)", method="a")
    assert len(rows) == 2

    estimates = [float(row.estimate) for row in rows]
    errors = [float(row.std_err) for row in rows]
    # Stata: (0 vs 1) -.8134023 se .0699776 ; (1 vs 2) 1.335623 se .066388
    np.testing.assert_allclose(estimates, [-0.8134023, 1.335623], rtol=2e-6)
    np.testing.assert_allclose(errors, [0.0699776, 0.066388], rtol=2e-5)

    # The direction is deliberate: adjacent reports low-vs-high, the reference
    # contrast reports high-vs-low, so the first pair flips sign.
    reference = fitted.contrast("C(g)", method="r")
    assert float(rows[0].estimate) == pytest.approx(
        -float(reference[0].estimate), rel=1e-12
    )


def test_contrast_grand_matches_stata(fitted):
    rows = fitted.contrast("C(g)", method="g")
    assert len(rows) == 3

    estimates = [float(row.estimate) for row in rows]
    errors = [float(row.std_err) for row in rows]
    np.testing.assert_allclose(
        estimates, [-0.0970605, 0.7163418, -0.6192813], rtol=2e-6
    )
    np.testing.assert_allclose(errors, [0.0412958, 0.0389124, 0.0392705], rtol=2e-5)


def test_pwcompare_matches_stata(fitted):
    rows = fitted.pairwise_compare("C(g)")
    assert len(rows) == 3

    estimates = [float(row.estimate) for row in rows]
    # Stata: 1 vs 0 .8134023 ; 2 vs 0 -.5222208 ; 2 vs 1 -1.335623
    np.testing.assert_allclose(estimates, [0.8134023, -0.5222208, -1.335623], rtol=2e-6)


def test_contrast_rejects_unimplemented_methods(fitted):
    for method in ("h", "m", "nope"):
        with pytest.raises(UnsupportedError):
            fitted.contrast("C(g)", method=method)


def test_pwcompare_accepts_bonferroni_and_rejects_the_rest(fitted):
    """CHANGED BY ROUND 228. This asserted that every ``mcompare`` adjustment was refused, and ``bonferroni`` is now
    implemented -- so the assertion was stale rather than wrong about the code it once described.

    MEASURED on StataNow 19.5 (``pwcompare g, mcompare(...)`` on a three-level factor, m = 3): ``bonferroni`` widens
    the interval to [-.2956841, .9520539] against ``noadjust``'s [.3556125, .892125], so it is a real behaviour and
    not a silently-ignored flag (which is what it used to be -- see the round that found the 1.0 divisor).

    The four that need machinery this package does not have stay refused.
    """

    adjusted = fitted.pairwise_compare("C(g)", adjust="bonferroni")
    plain = fitted.pairwise_compare("C(g)", adjust="noadjust")
    assert adjusted is not None
    # A correction must actually move the interval, otherwise "accepted" would mean "ignored".
    first_adjusted = adjusted[0]
    first_plain = plain[0]
    assert float(first_adjusted.ci_lower) < float(first_plain.ci_lower)
    assert float(first_adjusted.ci_upper) > float(first_plain.ci_upper)

    for method in ("tukey", "snk", "duncan", "dunnett"):
        with pytest.raises(UnsupportedError):
            fitted.pairwise_compare("C(g)", adjust=method)
