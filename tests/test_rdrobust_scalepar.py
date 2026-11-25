"""``rdrobust ..., scalepar(#)``: rescale the reported effect, not the inference.

Audit 8.13 recorded ``scalepar()`` as missing alongside ``deriv()``.

MEASURED on StataNow 19.5 (800 rows, ``rdrobust y x``):

    plain          RD Effect  .54407    z 5.2573
    scalepar(2)    RD Effect  1.0881    z 5.2573

1.0881 == 2 * .54407 exactly, AND THE z-STATISTIC DOES NOT MOVE. So the option expresses the same estimate in
different units -- the way ``eform`` reports an exponentiated coefficient while the test stays on the log scale -- and
it must NOT rescale the standard error into a different statistic.

Ours reproduces the contract: tau 0.509334 becomes 1.018667 under ``scalepar=2`` with z unchanged at 8.189139.

WIRED THROUGH THREE PLACES, which is why it took two attempts: ``rd_robust``'s signature, the internal
``_rdrobust_impl`` that actually builds the result, and the forwarding call between them. My first attempt added the
parameter to the public wrapper only and the value never reached the constructor, so ``scalepar=2`` returned the
unscaled fit while looking accepted -- the same "accepted and ignored" shape this project keeps finding, produced by
me while fixing it.

WHAT IS NOT DONE: ``deriv()`` (estimating the effect for a derivative order other than the mean) remains open. It is a
different estimator, not a rescaling, and audit 8.13's row for it stays open.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _data(seed: int = 4401, n: int = 800):
    rng = np.random.default_rng(seed)
    x = rng.uniform(-1, 1, n)
    y = 0.5 * (x >= 0) + 0.4 * x + rng.normal(size=n) * 0.3
    return pd.DataFrame({"y": y, "x": x})


def _fit(**kwargs):
    frame = _data()
    return ws.rd_robust(frame["y"], frame["x"], bandwidth=0.5, **kwargs)


def test_scalepar_is_accepted() -> None:
    """THE FEATURE: it was not a parameter."""

    assert _fit(scalepar=2.0) is not None


def test_the_effect_is_multiplied() -> None:
    base = float(_fit().tau)
    assert float(_fit(scalepar=2.0).tau) == pytest.approx(2.0 * base, rel=1e-12)


def test_a_negative_scale_flips_the_sign() -> None:
    """The scale is a units conversion, so a negative one is meaningful rather than an error."""

    base = float(_fit().tau)
    assert float(_fit(scalepar=-1.0).tau) == pytest.approx(-base, rel=1e-12)


def test_the_statistic_does_not_move() -> None:
    """THE MEASURED CONTRACT: Stata prints z 5.2573 with and without scalepar(2). A rescaled z would mean the option
    leaked into the inference."""

    assert float(_fit(scalepar=2.0).z) == pytest.approx(float(_fit().z), rel=1e-12)


def test_the_pvalue_does_not_move() -> None:
    assert float(_fit(scalepar=2.0).pvalue) == pytest.approx(
        float(_fit().pvalue), rel=1e-12
    )


def test_the_interval_is_rescaled_with_the_effect() -> None:
    """An interval that stayed put while the point estimate moved would be internally inconsistent."""

    base = _fit()
    scaled = _fit(scalepar=2.0)
    assert float(scaled.ci_lower) == pytest.approx(2.0 * float(base.ci_lower), rel=1e-12)
    assert float(scaled.ci_upper) == pytest.approx(2.0 * float(base.ci_upper), rel=1e-12)


def test_the_default_is_one() -> None:
    assert float(_fit(scalepar=1.0).tau) == pytest.approx(float(_fit().tau), rel=1e-12)


def test_omitting_it_leaves_the_estimate_untouched() -> None:
    """Every existing caller's output must stay as it was."""

    assert float(_fit().tau) == pytest.approx(0.509334, abs=1e-6)
