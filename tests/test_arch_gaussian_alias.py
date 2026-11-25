"""``arch ..., distribution(gaussian)``: an alias Stata accepts and this package refused.

``arch``'s ``distribution()`` grammar lists ``gaussian`` as another name for ``normal``. MEASURED on
StataNow 19.5 (800-point series, ``arch y, arch(1) garch(1)``), ``e(b)`` = ``[y, _cons, lnsig2, L1.arch,
L1.garch]``::

    distribution(normal)     -0.01312796  0.0169170716  -0.5210940263  0.2651038741
    distribution(gaussian)   -0.01312796  0.0169170716  -0.5210940263  0.2651038741

byte for byte. So refusing the name rejected a command Stata runs identically -- an unnecessary restriction
rather than a safeguard.

The normalisation also accepts any capitalisation and surrounding whitespace, matching the rest of the
package's option handling, and ``ged`` stays refused because that IS a different likelihood (round 118
established that the backend's GED has the opposite sign convention from Stata's).

SCOPE NOTE: these tests assert the DISTRIBUTION ALIAS only. They deliberately do not compare the fitted
parameters with Stata's, because on this fixture the package's own optimiser settles at a different point
(``alpha[1]`` at the zero boundary against Stata's 0.265). That is a separate convergence issue, recorded in
the audit table, and mixing it in here would make a passing alias test look like a passing estimator.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, `distribution(normal)` on the fixture below.
STATA_B = [-0.01312796, 0.0169170716, -0.5210940263, 0.2651038741]


def _series(seed: int = 3301) -> pd.Series:
    rng = np.random.default_rng(seed)
    n = 800
    noise = rng.normal(size=n)
    for index in range(1, n):
        noise[index] += 0.3 * noise[index - 1]
    values = (0.001 + 0.3 * np.sqrt(0.0001 + 0.5 * noise**2)) * noise
    return pd.Series(values, name="y")


def _loglike(dist) -> float:
    result = ws.GARCH(_series(), p=1, q=1, dist=dist).fit()
    return float(result.llf)


def test_gaussian_is_accepted() -> None:
    """THE REGRESSION: this raised ValueError("dist must be 'normal' or 't'")."""

    value = _loglike("gaussian")
    assert np.isfinite(value)


def test_gaussian_equals_normal_exactly() -> None:
    """The two spellings are the same distribution, so the fit must be identical bit for bit."""

    assert _loglike("gaussian") == _loglike("normal")


@pytest.mark.parametrize("spelling", ["Gaussian", "GAUSSIAN", "gAuSsIaN", "  gaussian  "])
def test_the_alias_is_case_and_space_insensitive(spelling: str) -> None:
    assert _loglike(spelling) == _loglike("normal")


def test_normal_is_still_accepted_after_the_normalisation() -> None:
    assert np.isfinite(_loglike("normal"))


def test_an_unknown_distribution_is_still_refused() -> None:
    with pytest.raises(ValueError, match="dist must be"):
        ws.GARCH(_series(), p=1, q=1, dist="logistic")


def test_ged_is_no_longer_refused() -> None:
    """THIS ASSERTION IS NOW STALE AND IS INVERTED RATHER THAN DELETED.

    It was written when `ged` was refused, on the reasoning that its likelihood had not been made to agree with
    Stata's. That was later established: tests/test_garch_ged.py pins the log-likelihood to Stata's
    -89.036860951640 within 1e-3 on its own fixture. Keeping the old expectation would force a working feature
    to stay switched off, so the test now records the change.
    """

    assert ws.GARCH(_series(), p=1, q=1, dist="ged").fit() is not None


def test_the_error_message_names_the_alias() -> None:
    """A caller who typed something wrong should learn that `gaussian` works."""

    with pytest.raises(ValueError, match="gaussian"):
        ws.GARCH(_series(), p=1, q=1, dist="logistic")


def test_t_is_unaffected_by_the_alias_plumbing() -> None:
    """The normalisation runs before the accepted-set check; `t` must pass through unchanged."""

    result = ws.GARCH(_series(), p=1, q=1, dist="t").fit()
    assert np.isfinite(float(result.llf))
    assert float(result.llf) != pytest.approx(_loglike("normal"), rel=1e-6)
