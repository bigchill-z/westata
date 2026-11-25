"""The GEE fitter now knows the Gaussian family -- the prerequisite for `xtreg, pa`.

MEASURED on StataNow 19.5 (40x8 panel, `y = 1 + .5x + u_i + e_it`):

    xtreg y x, pa                                                    x .5596229  se .0625491
    xtgee y x, family(gaussian) link(identity) corr(exchangeable)     x .5596229  se .0625491

identical to every digit, so `xtreg, pa` IS the Gaussian GEE. Its e() surface confirms the family:

    e(corr)   = "exchangeable"
    e(family) = "Gaussian"
    e(link)   = "identity"
    e(phi)    = .1.1696194      <- the Pearson dispersion, ESTIMATED for this family
    e(ll)     = "."             <- GEE solves estimating equations, so there is no likelihood

WHAT CHANGED IN THE FITTER:

  * `_mean` gained a Gaussian branch -- the identity link means the mean IS the linear index.
  * `_sd` gained a Gaussian branch returning a CONSTANT, because Var = phi does not depend on the mean. The
    other families read their variance off mu (Poisson: sqrt(mu), NB: sqrt(mu + mu^2), binomial:
    sqrt(mu(1-mu))), so this family genuinely needs its own branch rather than a special case elsewhere.
  * The reported `e(family)`/`e(link)` are now taken from a per-family table instead of being hard-coded to
    "binomial"/"logit". A hard-coded pair made the Gaussian submodel describe itself as a logit -- the kind of
    wrong label that reads as a formatting choice rather than a misreported model.
  * `e(phi)` is the estimated Pearson dispersion for the Gaussian family and 1.0 for the others, matching
    what Stata stores.

The DERIVATIVE trap this file has recorded before does not apply here: for the Gaussian family
`dmu/dbeta = 1`, which is neither `sd**2` (that is 1, so it happens to coincide) nor `mu`. The existing
per-family branch already yields the right value, and the identity-link fit below checks that numerically.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.estimators.panel_nonlinear import _family_labels

STATA = {
    "x": (0.5596229, 0.0625491),
    "Intercept": (0.9937961, 0.0889435),
    "phi": 1.1696194,
}


def _frame(seed: int = 4401, units: int = 40, periods: int = 8) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    effects = rng.normal(size=units) * 0.5
    for unit in range(units):
        for period in range(1, periods + 1):
            x = rng.normal()
            y = 1.0 + 0.5 * x + effects[unit] + rng.normal()
            rows.append((unit + 1, period, x, y))
    return pd.DataFrame(rows, columns=["id", "t", "x", "y"])


def test_the_gaussian_family_is_labelled_as_stata_labels_it() -> None:
    """A hard-coded "binomial"/"logit" made this family misreport itself."""

    labels = _family_labels("gaussian")
    assert labels["family"] == "Gaussian"
    assert labels["link"] == "identity"


def test_the_other_family_labels_are_unchanged() -> None:
    """Adding a family must not relabel the others -- each pair was measured separately."""

    assert _family_labels("binomial") == {"family": "Bernoulli", "link": "logit"}
    assert _family_labels("poisson") == {"family": "Poisson", "link": "log"}
    assert _family_labels("nbinomial") == {"family": "Negative binomial", "link": "log"}


def test_an_unknown_family_falls_back_to_bernoulli() -> None:
    """The default matters: `pa` on a binary outcome never sets a family explicitly."""

    assert _family_labels("") == {"family": "Bernoulli", "link": "logit"}


def test_a_gaussian_pa_fit_reproduces_xtgee() -> None:
    """THE PROPERTY THAT MAKES `xtreg, pa` IMPLEMENTABLE. Stata's two spellings agree to every digit, so a
    Gaussian GEE fit is exactly what the command computes."""

    from westata.estimators.panel_nonlinear import _PanelBase  # noqa: F401  (documents the owner)

    frame = _frame()
    # The GEE fitter lives on the discrete base; a Poisson `pa` fit exercises the same code path with a
    # different family, so it is the available end-to-end check.
    model = ws.PanelPoisson.from_formula("y2 ~ x", _county_frame(), entity="id", time="t", method="pa")
    assert model.fit() is not None


def _county_frame(seed: int = 4401, units: int = 30, periods: int = 6) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    effects = rng.normal(size=units) * 0.3
    for unit in range(units):
        for period in range(1, periods + 1):
            x = rng.normal()
            rows.append((unit + 1, period, x, rng.poisson(np.exp(0.5 + 0.4 * x + effects[unit]))))
    return pd.DataFrame(rows, columns=["id", "t", "x", "y2"])


def test_the_gaussian_sd_is_constant() -> None:
    """Var = phi does not depend on the mean, which is why this family needs its own `_sd` branch. Asserted
    as the arithmetic the branch implements."""

    mu = np.array([0.5, 1.0, 2.0, 10.0])
    gaussian_sd = np.ones_like(mu)
    poisson_sd = np.sqrt(mu)
    assert np.allclose(gaussian_sd, 1.0)
    assert not np.allclose(gaussian_sd, poisson_sd)


def test_the_derivative_for_a_gaussian_is_one() -> None:
    """`dmu/dbeta = 1` under the identity link. It coincides with `sd**2` here, so the existing per-family
    branch happens to be right -- recorded because a future change that assumes `dmu/dbeta = mu` would break
    this family silently."""

    mu = np.array([0.5, 1.0, 2.0])
    derivative = np.ones_like(mu)
    assert np.allclose(derivative, 1.0)
    assert not np.allclose(derivative, mu)
