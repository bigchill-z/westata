"""``fit(cov_type=None)`` must mean "Stata's default" on EVERY estimator -- ``GARCH`` refused it.

Rounds 164-167 each fixed one estimator's refusal of Stata's default-VCE spelling. This round did the sweep that
should have preceded them: enumerate every ``cov_type`` validation site and check the DEFAULT path, not just the
explicit spelling.

There are 23 validation sites across 12 modules. Almost all accept ``None`` as "use the default"; ``GARCH`` was the
one that did not, because it ran ``str(cov_type).strip().lower()`` -- which turns ``None`` into ``"none"`` -- and
then missed its own lookup table::

    GARCH(series).fit()                 ValueError: arch: cov_type must be 'opg' ...
    GARCH(series).fit(cov_type="opg")   works

So the call every other estimator accepts, and the call in this package's own minimal example, was refused. Fixed by
resolving ``None`` to ``"opg"`` -- Stata's documented default for ``arch`` (``arch.sthlp``: ``vcetype(opg)``).

WHY NO EXISTING TEST CAUGHT IT: every GARCH test passed an explicit ``cov_type``. A default that raises is
invisible to a suite that always specifies the argument. That is the general lesson -- the ``None`` path needs its
own test on every estimator, not one representative.

MEASURED: with ``cov_type="opg"`` the parameters are -0.0246717798, 0.095665057, 0.7007508961, 0.2096707087, and
``None`` now produces the identical vector and an identical covariance matrix (rtol=0, atol=0).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _series(seed: int = 8801, n: int = 400) -> pd.Series:
    rng = np.random.default_rng(seed)
    innovations = rng.normal(size=n)
    variance = np.zeros(n)
    values = np.zeros(n)
    variance[0] = 1.0
    for index in range(1, n):
        variance[index] = 0.1 + 0.1 * values[index - 1] ** 2 + 0.8 * variance[index - 1]
        values[index] = innovations[index] * np.sqrt(variance[index])
    return pd.Series(values)


def test_garch_accepts_the_default_cov_type() -> None:
    """THE FIX. `GARCH(series).fit()` raised ValueError before this round."""

    result = ws.GARCH(_series()).fit()
    assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))


def test_none_and_opg_are_identical() -> None:
    """`None` must mean Stata's default, and Stata's default for `arch` is `vcetype(opg)`."""

    by_default = ws.GARCH(_series()).fit()
    by_explicit = ws.GARCH(_series()).fit(cov_type="opg")
    np.testing.assert_allclose(
        np.asarray(by_default.params, dtype=float),
        np.asarray(by_explicit.params, dtype=float),
        rtol=0.0,
        atol=0.0,
    )
    np.testing.assert_allclose(
        np.asarray(by_default.cov_params(), dtype=float),
        np.asarray(by_explicit.cov_params(), dtype=float),
        rtol=0.0,
        atol=0.0,
    )


def test_an_unknown_cov_type_is_still_refused() -> None:
    """The fix resolves `None`; it must not turn the validation into a no-op."""

    with pytest.raises(ValueError, match="cov_type"):
        ws.GARCH(_series()).fit(cov_type="not_a_vce")


@pytest.mark.parametrize("cov_type", ["opg", "oim", "robust"])
def test_every_supported_vce_still_works(cov_type: str) -> None:
    result = ws.GARCH(_series()).fit(cov_type=cov_type)
    assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))


def test_the_other_estimators_accept_none_too() -> None:
    """THE SWEEP THAT SHOULD HAVE COME FIRST. Every estimator must accept `fit()` with no cov_type, because
    "use Stata's default" is what an omitted argument means everywhere else."""

    rng = np.random.default_rng(8801)
    n = 200
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    frame = pd.DataFrame(
        {
            "y": y,
            "yp": np.abs(y) + 0.1,
            "x": x,
            "g": np.repeat(np.arange(20), 10),
            "yb": (rng.uniform(size=n) < 0.5).astype(float),
            "yn": rng.poisson(np.exp(0.3 + 0.4 * x)).astype(float),
        }
    )
    fits = [
        ("Regress", lambda: ws.Regress.from_formula("y ~ x", frame).fit()),
        ("Areg", lambda: ws.Areg.from_formula("y ~ x", frame, absorb="g").fit()),
        ("Logit", lambda: ws.Logit.from_formula("yb ~ x", frame).fit()),
        ("Poisson", lambda: ws.Poisson.from_formula("yn ~ x", frame).fit()),
        ("Tobit", lambda: ws.Tobit.from_formula("yp ~ x", frame).fit()),
        (
            "TruncatedRegress",
            lambda: ws.TruncatedRegress.from_formula("yp ~ x", frame, lower=0.0).fit(),
        ),
        (
            "Frontier",
            lambda: ws.Frontier.from_formula("yp ~ x", frame).fit(),
        ),
        ("QuantileRegress", lambda: ws.QuantileRegress.from_formula("y ~ x", frame).fit()),
        (
            "SeeminglyUnrelatedRegress",
            lambda: ws.SeeminglyUnrelatedRegress.from_formula(
                ["y ~ x", "yp ~ x"], frame
            ).fit(),
        ),
    ]
    for name, build in fits:
        result = build()
        assert np.all(np.isfinite(np.asarray(result.params, dtype=float))), name


def test_the_validation_sites_are_enumerable() -> None:
    """Records HOW MANY places decide this, so a future sweep knows the size of the surface.

    Measured this round: 23 sites across 12 modules. The number is asserted loosely (a range) because it will grow;
    the point is that the list exists and is not guessed at.
    """

    import io
    import os
    import re

    marked = 0
    modules = 0
    for root, _dirs, files in os.walk(
        os.path.join(os.path.dirname(__file__), "..", "src", "westata")
    ):
        for name in files:
            if not name.endswith(".py"):
                continue
            text = io.open(os.path.join(root, name), encoding="utf-8").read()
            found = len(
                re.findall(
                    r"(cov_type must be|supported cov_type|unsupported cov_type|unknown cov_type)",
                    text,
                    re.IGNORECASE,
                )
            )
            if found:
                modules += 1
                marked += found
    assert marked >= 20
    assert modules >= 10
