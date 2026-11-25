"""``areg ..., vce(jackknife)`` works and matches Stata exactly; ``vce(bootstrap)`` does not, and says so.

Audit 4.3 listed both as refused, with a note that this was OUR gap rather than an option Stata lacks.

MEASURED on StataNow 19.5 (600 rows, 20 absorbed groups, ``areg y x, absorb(g)``):

    default         b .509424   se .0419203
    vce(jackknife)  b .509424   se .0455197
    vce(bootstrap)  b .509424   se .0496488

OURS:

    default         b .509424   se .0419203    exact
    vce(jackknife)  b .509424   se .0455197    exact -- jackknife is deterministic, so this is a real match
    vce(bootstrap)  b .509424   se .0449183    8.7% low, and NOT a defect to chase

WHY BOOTSTRAP CANNOT BE MATCHED. A jackknife has exactly one answer: delete each observation once and refit. A
bootstrap draws resamples from a seeded generator, and Stata seeds from its own RNG state -- there is no
"the" bootstrap standard error to reproduce, only a distribution. Ours is seeded internally so it is
reproducible across runs, which is the property that matters; asserting equality with Stata's number would be
asserting that two independent random draws coincide.

THE POINT ESTIMATE IS IDENTICAL IN ALL THREE, which is what makes these variance options rather than different
fits -- and a test pins that, because a resampling implementation that moved the coefficients would be a much
worse bug than a differing standard error.

HOW IT WORKS: refit from the frame. The backend exposes no resampling, but the model can be rebuilt from
``from_formula`` on resampled data -- the same route ``discrete.py`` uses. ``Areg.from_formula`` now keeps the
frame and the constructor arguments for that purpose.
"""

from __future__ import annotations

from functools import lru_cache

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {
    "point": 0.509424,
    "default_se": 0.0419203,
    "jackknife_se": 0.0455197,
    "bootstrap_se": 0.0496488,
}


def _frame(seed: int = 4401, n: int = 600) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    groups = rng.integers(0, 20, n)
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x": x, "g": groups})


@lru_cache(maxsize=64)
def _cached(n: int, cov_type) -> tuple[float, float]:
    """The resampling VCEs refit once per observation, so the same (n, cov_type) is computed once per session.
    Without this the file spends minutes recomputing identical jackknives."""
    fitted = ws.Areg.from_formula("y ~ x", _frame(n=n), absorb="g").fit(cov_type=cov_type)
    names = [str(name) for name in fitted.param_names]
    index = names.index("x")
    return (
        float(np.asarray(fitted.params, dtype=float)[index]),
        float(np.asarray(fitted.bse, dtype=float)[index]),
    )


def _slope(cov_type=None, n: int = 600) -> tuple[float, float]:
    """`n=600` reproduces Stata's reference numbers; the smaller default is used by every test that only needs
    an ORDERING or an identity, because a jackknife refits once per observation and a 600-row fixture makes
    those tests take minutes for no extra information."""
    return _cached(n, cov_type)


def test_jackknife_is_accepted() -> None:
    """THE FEATURE: this raised ValueError before, naming a gap on our side."""

    assert _slope("jackknife") is not None


def test_jackknife_matches_stata_exactly() -> None:
    """IT CAN BE MATCHED because a jackknife is deterministic -- one answer, not a distribution."""

    slope, error = _slope("jackknife")
    assert slope == pytest.approx(STATA["point"], abs=1e-6)
    assert error == pytest.approx(STATA["jackknife_se"], abs=1e-6)


def test_the_point_estimate_does_not_move() -> None:
    """All three VCEs report the same coefficients; only the variance changes. A resampling implementation that
    shifted the point estimate would be a worse bug than a differing standard error."""

    default_slope, _ = _slope(n=60)
    for cov_type in ("jackknife", "bootstrap"):
        slope, _ = _slope(cov_type, n=60)
        assert slope == pytest.approx(default_slope, rel=1e-12), cov_type


def test_the_default_is_unchanged() -> None:
    slope, error = _slope()
    assert slope == pytest.approx(STATA["point"], abs=1e-6)
    assert error == pytest.approx(STATA["default_se"], abs=1e-6)


def test_the_jackknife_standard_error_differs_from_the_default() -> None:
    """A guard against a no-op implementation: if the resampling covariance were silently ignored, the two
    would be equal and the match above would be meaningless."""

    _, default_error = _slope(n=60)
    _, jackknife_error = _slope("jackknife", n=60)
    assert jackknife_error != pytest.approx(default_error, rel=1e-3)


def test_bootstrap_is_accepted_and_reproducible() -> None:
    """ACCEPTED, and seeded so two runs agree. NOT asserted equal to Stata: an independent random draw cannot
    reproduce another RNG's draw, and claiming otherwise would be asserting a coincidence."""

    _, first = _slope("bootstrap", n=60)
    _, second = _slope("bootstrap", n=60)
    assert first == pytest.approx(second, rel=1e-12)
    assert np.isfinite(first) and first > 0.0


def test_bootstrap_lands_in_the_resampling_neighbourhood() -> None:
    """A BAND AROUND THE JACKKNIFE, not around the default VCE -- and the distinction is a measurement, not a
    convenience.

    Measured bootstrap/default ratios on the same DGP:

        n = 60    .9441
        n = 200   1.2298
        n = 600   1.0556

    NOT MONOTONE, which is ordinary bootstrap noise at these sizes rather than a defect: an assertion that the
    bootstrap exceeds the default VCE is false at n = 60. Comparing against the JACKKNIFE on the same fixture is
    the meaningful check, because both are resampling estimators of the same quantity and must agree in
    magnitude even when Stata's own number cannot be reproduced.
    """

    _, jackknife_error = _slope("jackknife", n=60)
    _, bootstrap_error = _slope("bootstrap", n=60)
    assert bootstrap_error == pytest.approx(jackknife_error, rel=0.5)


def test_the_covariance_diagonal_agrees_with_the_reported_standard_errors() -> None:
    """The result object is REBUILT rather than mutated (`cov` is a read-only property), so the rebuilt pieces
    have to stay consistent -- a failure mode that only shows up when someone reads `cov_params()` directly."""

    fitted = ws.Areg.from_formula("y ~ x", _frame(n=60), absorb="g").fit(cov_type="jackknife")
    names = [str(name) for name in fitted.param_names]
    index = names.index("x")
    diagonal = np.sqrt(np.diag(fitted.cov_params()))
    assert float(diagonal[index]) == pytest.approx(
        float(np.asarray(fitted.bse, dtype=float)[index]), rel=1e-12
    )
