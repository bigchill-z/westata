"""``zinb ..., vce(jackknife)``: confirms the previous round's rescaling fix covers the whole count family.

Round 117 found ``nbreg``'s jackknife dispersion error was divided by alpha twice, because ``_rescale_extra_params``
applies the delta-method factor (``d ln a / da = 1/a``) to a covariance that a resampling VCE had already built on the
lnalpha scale. The fix keys on ``_backend_cov_skipped``; this file checks that ``zinb`` -- a DIFFERENT class, with an
inflation equation as well -- reaches the same branch.

MEASURED on StataNow 19.5 (120 rows, ``zinb y x, inflate(x)``):

                        oim                 jackknife
    y:x                 .1643514            .1496406
    inflate:x           .3501332            .3469513
    /lnalpha            .99113 (V .98232963)   1.07037 (V 1.1457332)

Ours: .16435 / .14964, .35013 / .34695, 1.07037 -- every one matching.

WHY THIS IS WORTH ITS OWN FILE rather than an extra assertion in the nbreg test: zinb carries TWO equations plus the
dispersion, so a fix that keyed on the number of "extra" parameters, or on a class name, would pass nbreg and fail
here. The check is that the resampling path is chosen by HOW THE COVARIANCE WAS PRODUCED, not by which model asked.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {
    "slope_oim": 0.1643514,
    "slope_jackknife": 0.1496406,
    "inflate_oim": 0.3501332,
    "inflate_jackknife": 0.3469513,
    "lnalpha_jackknife": 1.07037,
}


def _frame(seed: int = 4401, n: int = 120) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    mu = np.exp(0.5 + 0.3 * x)
    scale = rng.gamma(1.0 / 0.4, 0.4, n)
    counts = rng.poisson(scale * mu).astype(float)
    counts[rng.random(n) < 0.25] = 0.0
    return pd.DataFrame({"y": counts, "x": x})


def _fit(**kwargs):
    model = ws.ZeroInflatedNegativeBinomial.from_formula(
        "y ~ x", _frame(), inflate="x"
    )
    return model.fit(**kwargs)


def _by_name(fitted, attr: str, name: str) -> float:
    names = [str(entry) for entry in fitted.param_names]
    return float(np.asarray(getattr(fitted, attr), dtype=float)[names.index(name)])


def test_the_model_based_fit_matches_stata() -> None:
    """The fixture guard, covering BOTH equations -- a mismatch in either would make the jackknife comparison
    meaningless."""

    assert _by_name(_fit(), "bse", "x") == pytest.approx(STATA["slope_oim"], abs=1e-5)
    assert _by_name(_fit(), "bse", "inflate:x") == pytest.approx(
        STATA["inflate_oim"], abs=1e-4
    )


def test_the_slope_error_under_jackknife_matches_stata() -> None:
    assert _by_name(_fit(cov_type="jackknife"), "bse", "x") == pytest.approx(
        STATA["slope_jackknife"], abs=1e-5
    )


def test_the_inflation_equation_error_under_jackknife_matches_stata() -> None:
    """The second equation is where a class-name-keyed fix would have gone wrong."""

    assert _by_name(
        _fit(cov_type="jackknife"), "bse", "inflate:x"
    ) == pytest.approx(STATA["inflate_jackknife"], abs=1e-4)


def test_the_dispersion_is_not_inflated_by_one_over_alpha() -> None:
    """THE REGRESSION GUARD FOR ROUND 117's DEFECT. A double-applied delta factor put nbreg's dispersion near 17
    where Stata reports 1.79; here the bound is 2 against a measured 1.07037, so the same mistake cannot return
    unnoticed."""

    assert _by_name(_fit(cov_type="jackknife"), "bse", "/lnalpha") == pytest.approx(
        STATA["lnalpha_jackknife"], abs=1e-3
    )
    assert _by_name(_fit(cov_type="jackknife"), "bse", "/lnalpha") < 2.0


def test_the_point_estimates_do_not_move() -> None:
    plain = np.asarray(_fit().params, dtype=float)
    resampled = np.asarray(_fit(cov_type="jackknife").params, dtype=float)
    assert np.allclose(plain, resampled, atol=0.0)


def test_the_delta_method_still_applies_on_the_backend_path() -> None:
    """The other direction: an ordinary fit's dispersion covariance really is on the alpha scale, so the
    conversion must remain. Stata's oim V[lnalpha] is .98232963."""

    assert _by_name(_fit(), "bse", "/lnalpha") == pytest.approx(
        float(np.sqrt(0.98232963)), abs=1e-4
    )
