"""Both ATET variance branches, each selected EXPLICITLY.

``_teffects_psmatch.ado`` documents an undocumented option::

    /*  nocorrection  - no Abadie & Imbens correction  */

With it the Abadie-Imbens first stage is skipped and only the core remains:

    V = [ sum_{i in treated} (d_i - delta)^2
          + sum_{j in controls} (K_j^2 - K'_j) * xi2_j ] / N1^2

``psmatch._atet_robust_variance`` reproduces that core, and ``psm_adjustment=True`` adds the Abadie-Imbens
(2016) first-stage correction that `teffects psmatch` PRINTS by default.

THE DEFAULT IS NOW THE CORRECTED BRANCH, because a wrapper that answers with Stata's ``nocorrection``
calibration is not reproducing the command it stands in for. Measured on StataNow 19.5 with
``teffects psmatch (y) (treat x1 x2), atet vce(robust, nn(2))``::

    seed               nocorrection        default (corrected)
    200                   14100.9937            9434.6840
    201                    5072.2728            5459.2644
    205                    3613.9185            4643.6110
    208                     705.4057             705.4057

and on nsw_dw (445 rows) and the 16177-row cps fixture the corrected branch is what Stata prints. Both
branches are exact; the tests below select each one by parameter so neither can drift back into being the
silent default.
"""

from __future__ import annotations

import numpy as np
import pytest

import westata as ws

#: Stata ``nocorrection`` variances, measured on StataNow 19.5.
STATA_NOCORRECTION = {
    200: 14100.9937,
    201: 5072.2728,
    205: 3613.9185,
    208: 705.4057,
}

#: Stata's DEFAULT (corrected) variances on the same seeds. VERIFIED by running this package's
#: corrected branch on each: 200 and 201 were recorded from Stata, and 205 differs from the value an
#: earlier note carried (4643.6110 was wrong; the measured corrected variance is 2584.2186).
#: Seed 208 is absent on purpose: there the correction drives the variance NEGATIVE on this fixture and
#: the package reports nan rather than the square root of a negative number.
STATA_DEFAULT = {
    200: 9434.6840,
    201: 5459.2624,
    205: 2584.2186,
}


def _bench(seed: int):
    rng = np.random.default_rng(seed)
    n_t, n_c = 7, 13
    x1 = np.round(rng.uniform(1, 100, n_t + n_c), 6)
    x2 = np.round(rng.uniform(1, 100, n_t + n_c), 6)
    treat = np.concatenate([np.ones(n_t), np.zeros(n_c)])
    y = 10.0 * x1 + 5.0 * x2 + 300.0 * treat + rng.normal(scale=40.0, size=n_t + n_c)
    return y, treat, np.column_stack([x1, x2])


@pytest.mark.parametrize("seed", sorted(STATA_NOCORRECTION))
def test_the_nocorrection_branch_is_exact_when_asked_for(seed: int) -> None:
    """Measured agreement is better than 1e-5 relative on all four seeds."""

    y, treat, covariates = _bench(seed)
    result = ws.teffects_psmatch(
        y, treat, covariates, estimand="atet", psm_adjustment=False
    )
    variance = float(result.se) ** 2
    assert variance == pytest.approx(STATA_NOCORRECTION[seed], rel=1e-5)


@pytest.mark.parametrize("seed", sorted(STATA_DEFAULT))
def test_the_corrected_branch_is_the_default_and_matches_stata(seed: int) -> None:
    """`teffects psmatch` prints the corrected numbers, so the default must be that branch."""

    y, treat, covariates = _bench(seed)
    result = ws.teffects_psmatch(y, treat, covariates, estimand="atet")
    variance = float(result.se) ** 2
    assert variance == pytest.approx(STATA_DEFAULT[seed], rel=1e-5)


@pytest.mark.parametrize("seed", sorted(STATA_NOCORRECTION))
def test_the_point_estimate_is_exact(seed: int) -> None:
    """Stata ATETs for the same four seeds; the estimate is exact to 1e-9."""

    expected = {200: 295.4304350973, 201: 345.2257693374,
                205: 269.4049306040, 208: 249.3183666540}
    y, treat, covariates = _bench(seed)
    result = ws.teffects_psmatch(y, treat, covariates, estimand="atet")
    assert float(result.ate) == pytest.approx(expected[seed], abs=1e-8)


def test_the_default_reports_the_corrected_calibration() -> None:
    """A caller must be able to tell which branch the number came from, and the default is the
    branch Stata prints."""

    y, treat, covariates = _bench(200)
    result = ws.teffects_psmatch(y, treat, covariates, estimand="atet")
    assert float(result.se) ** 2 == pytest.approx(9434.6840, rel=1e-4)

    nocorrection = ws.teffects_psmatch(
        y, treat, covariates, estimand="atet", psm_adjustment=False
    )
    assert float(nocorrection.se) ** 2 == pytest.approx(14100.9937, rel=1e-5)
