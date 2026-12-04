"""The ATET variance equals Stata's ``nocorrection`` branch exactly.

``_teffects_psmatch.ado`` documents an undocumented option::

    /*  nocorrection  - no Abadie & Imbens correction  */

With it the Abadie-Imbens second stage is skipped and only the core remains:

    V = [ sum_{i in treated} (d_i - delta)^2
          + sum_{j in controls} (K_j^2 - K_j) * xi2_j ] / N1^2

``psmatch._atet_robust_variance`` reproduces that core. Measured on StataNow 19.5 with
``teffects psmatch (y) (treat x1 x2), atet vce(robust, nn(2)) nocorrection``:

    seed 200  14100.9937     seed 201   5072.2728
    seed 205   3613.9185     seed 208    705.4057

Stata's DEFAULT (correction on) adds a term this package does not reproduce:

    seed 200  -4666.31   seed 201  +386.99   seed 205  -1029.70   seed 208  0.00   nsw_dw -7542.74

The sign flips across datasets, matching Abadie-Imbens (2016) Theorem 2. Two facts establish that
the term is fused into the robust xi^2 aggregation rather than being a separable additive stage:

  * ``vce(iid)`` is bit-identical with and without ``nocorrection`` on every dataset tested
    (144692.2632 / 4228.9458 / 3712.9296 / 978.2111 / nsw_dw 658639.7617), so the correction
    exists only in the robust branch.
  * the correction moves strongly with ``nn(#)``: seed 200 gives
    -4666.31 / -6832.15 / -5120.16 / -6527.88 for h = 2 / 3 / 4 / 5.

Consequently ``variance_matches_stata`` stays False: the number is exact against the
``nocorrection`` branch, not against Stata's default output.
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


def _bench(seed: int):
    rng = np.random.default_rng(seed)
    n_t, n_c = 7, 13
    x1 = np.round(rng.uniform(1, 100, n_t + n_c), 6)
    x2 = np.round(rng.uniform(1, 100, n_t + n_c), 6)
    treat = np.concatenate([np.ones(n_t), np.zeros(n_c)])
    y = 10.0 * x1 + 5.0 * x2 + 300.0 * treat + rng.normal(scale=40.0, size=n_t + n_c)
    return y, treat, np.column_stack([x1, x2])


@pytest.mark.parametrize("seed", sorted(STATA_NOCORRECTION))
def test_the_variance_matches_statas_nocorrection_branch(seed: int) -> None:
    """Measured agreement is better than 1e-5 relative on all four seeds."""

    y, treat, covariates = _bench(seed)
    result = ws.teffects_psmatch(y, treat, covariates, estimand="atet")
    variance = float(result.se) ** 2
    assert variance == pytest.approx(STATA_NOCORRECTION[seed], rel=1e-5)


@pytest.mark.parametrize("seed", sorted(STATA_NOCORRECTION))
def test_the_point_estimate_is_exact(seed: int) -> None:
    """Stata ATETs for the same four seeds; the estimate is exact to 1e-9."""

    expected = {200: 295.4304350973, 201: 345.2257693374,
                205: 269.4049306040, 208: 249.3183666540}
    y, treat, covariates = _bench(seed)
    result = ws.teffects_psmatch(y, treat, covariates, estimand="atet")
    assert float(result.ate) == pytest.approx(expected[seed], abs=1e-8)


def test_the_default_reports_the_nocorrection_calibration() -> None:
    """A caller must be able to tell which branch the number came from."""

    y, treat, covariates = _bench(200)
    result = ws.teffects_psmatch(y, treat, covariates, estimand="atet")
    # Stata's DEFAULT for this dataset is 9434.6840; the package reports the nocorrection value.
    assert float(result.se) ** 2 != pytest.approx(9434.6840, rel=1e-4)
    assert result.variance_matches_stata is False
