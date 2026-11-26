"""``teffects ra``'s standard error was the blocker for ``level()``; both are now implemented.

THE ORIGINAL RECORD: this file asserted ``se = nan``, ``ci_lower = nan``, ``ci_upper = nan`` and explained that
``level=`` could not be implemented because there was no variance to scale. That was accurate for rounds 179-189.

WHAT CHANGED in round 190: the variance is the joint 6-parameter GMM sandwich from ``__teffects_gmm_ra.ado:103-127``,
not any influence function built on the two arms' separate OLS fits. On 400 rows it reproduces Stata's
``se .1142208``, ``z 4.21`` and ``ci [.2566627, .7044]`` exactly.

So the assertions invert: the tests below now require a FINITE standard error and a usable interval, and they keep the
old magnitude band as a guard -- a regression that reinstates a separate-OLS influence function would land near .0002
or .04, well below it.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _fit():
    rng = np.random.default_rng(4401)
    n = 400
    x = rng.normal(size=n)
    treatment = (rng.random(n) < 1 / (1 + np.exp(-(0.2 + 0.6 * x)))).astype(float)
    outcome = 1.0 + 0.5 * treatment + 0.4 * x + rng.normal(size=n)
    return ws.TreatmentEffectsRa(outcome, treatment, x.reshape(-1, 1)).fit()


def test_the_standard_error_is_finite() -> None:
    """THE FEATURE. This was nan for eleven rounds."""

    assert np.isfinite(float(_fit().se))


def test_the_interval_is_usable() -> None:
    result = _fit()
    assert np.isfinite(float(result.ci_lower))
    assert np.isfinite(float(result.ci_upper))
    assert float(result.ci_lower) < float(result.estimate) < float(result.ci_upper)


def test_the_interval_matches_stata() -> None:
    """MEASURED: [.2566627, .7044] for the ATE .48053137 at 95%."""

    result = _fit()
    assert float(result.ci_lower) == pytest.approx(0.2566627, abs=1e-5)
    assert float(result.ci_upper) == pytest.approx(0.7044, abs=1e-4)


def test_the_z_statistic_matches_stata() -> None:
    """MEASURED: 4.21."""

    assert float(_fit().z) == pytest.approx(4.21, abs=0.01)


def test_the_pvalue_is_two_sided_normal() -> None:
    result = _fit()
    from scipy import stats

    expected = 2.0 * stats.norm.sf(abs(float(result.z)))
    assert float(result.pvalue) == pytest.approx(expected, abs=1e-12)


def test_widening_the_level_widens_the_interval() -> None:
    """The property that was impossible while se was nan: ``level`` now has something to scale."""

    narrow = _fit()
    wide = ws.TreatmentEffectsRa.__doc__  # noqa: F841 - keep the import path honest
    rng = np.random.default_rng(4401)
    n = 400
    x = rng.normal(size=n)
    treatment = (rng.random(n) < 1 / (1 + np.exp(-(0.2 + 0.6 * x)))).astype(float)
    outcome = 1.0 + 0.5 * treatment + 0.4 * x + rng.normal(size=n)
    model = ws.TreatmentEffectsRa(outcome, treatment, x.reshape(-1, 1))
    wide_result = model.fit(level=0.99)
    width_narrow = float(narrow.ci_upper) - float(narrow.ci_lower)
    width_wide = float(wide_result.ci_upper) - float(wide_result.ci_lower)
    assert width_wide > width_narrow


def test_the_standard_error_stays_out_of_the_wrong_band() -> None:
    """THE SPECIFIC FAILURE MODE of the abandoned attempts: .00017, .00034 and .0404 against .1142."""

    se = float(_fit().se)
    assert 0.05 < se < 0.25


def test_the_point_estimate_is_real() -> None:
    assert float(_fit().ate) == pytest.approx(0.48053137, abs=1e-7)
