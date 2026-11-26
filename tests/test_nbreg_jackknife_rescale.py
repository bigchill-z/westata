"""``nbreg ..., vce(jackknife)``: the dispersion error was divided by alpha a second time.

Found while checking every resampling implementation after the ``zip`` keyword-forwarding defects.

MEASURED on StataNow 19.5 (150 rows, ``nbreg yc x``):

                        coef        se
    oim                 .482562     .0776991     (V[x] .00603715)
    vce(jackknife)      .482562     .0864158     (V[x] .00746768)
    vce(jackknife) /lnalpha         1.794458      (V[lnalpha] 3.2200789)

OURS BEFORE THE FIX: se_x was already .0864158 -- EXACT -- while se_lnalpha came out 17.14144. A ratio of 9.55, which
is 1/alpha = exp(2.2567).

THE CAUSE. ``_rescale_extra_params`` converts statsmodels' ``alpha`` to Stata's ``lnalpha`` by the delta method
(``d ln a / da = 1/a``), applied to BOTH the estimate and its covariance. That is right for the BACKEND covariance,
which lives on the alpha scale. A resampling VCE is different: it is built from REPLICATES OF THE REPORTED PARAMETERS,
which are already on the lnalpha scale, so dividing by alpha again inflates the dispersion variance by 1/alpha^2 while
leaving the slopes untouched -- which is exactly the pattern observed (slopes exact, dispersion off by a constant).

THE REPLICATES THEMSELVES WERE ALWAYS CORRECT. Computing the jackknife by hand over the 150 leave-one-out lnalpha
values gives 1.7946 against Stata's 1.794458, so the defect was purely in the post-processing.

WHY THE SLOPES MASKED IT: their rows and columns are not touched by the rescaling, so only the dispersion block is
wrong. A test that checked one coefficient's standard error would have passed this implementation.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {
    "coef": 0.482562,
    "se_oim": 0.0776991,
    "se_jackknife": 0.0864158,
    "se_jackknife_lnalpha": 1.794458,
}


def _frame(seed: int = 4401, n: int = 150) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    counts = rng.poisson(np.exp(0.3 + 0.4 * x)).astype(float)
    return pd.DataFrame({"yc": counts, "x": x})


def _fit(**kwargs):
    return ws.NegativeBinomial.from_formula("yc ~ x", _frame()).fit(**kwargs)


def _by_name(fitted, attr: str, name: str) -> float:
    names = [str(entry) for entry in fitted.param_names]
    return float(np.asarray(getattr(fitted, attr), dtype=float)[names.index(name)])


def test_the_model_based_errors_match_stata() -> None:
    """The fixture guard."""

    assert _by_name(_fit(), "bse", "x") == pytest.approx(STATA["se_oim"], abs=1e-6)


def test_the_slope_error_under_jackknife_matches_stata() -> None:
    """This was already correct before the fix -- which is why the defect hid behind it."""

    assert _by_name(_fit(cov_type="jackknife"), "bse", "x") == pytest.approx(
        STATA["se_jackknife"], abs=1e-5
    )


def test_the_dispersion_error_under_jackknife_matches_stata() -> None:
    """THE FIX: 17.14144 before, 1.7946 after, against Stata's 1.794458. The ratio was 1/alpha, i.e. the
    delta-method factor applied to an already-transformed covariance."""

    assert _by_name(_fit(cov_type="jackknife"), "bse", "/lnalpha") == pytest.approx(
        STATA["se_jackknife_lnalpha"], abs=1e-3
    )


def test_the_dispersion_error_is_not_inflated_by_one_over_alpha() -> None:
    """The specific failure, asserted as a bound rather than a number: an implementation that divides the
    resampling covariance by alpha again lands near 17, which is an order of magnitude outside this."""

    assert _by_name(_fit(cov_type="jackknife"), "bse", "/lnalpha") < 5.0


def test_the_point_estimates_do_not_move() -> None:
    """A VCE option estimates a variance."""

    plain = np.asarray(_fit().params, dtype=float)
    resampled = np.asarray(_fit(cov_type="jackknife").params, dtype=float)
    assert np.allclose(plain, resampled, atol=0.0)


def test_the_jackknife_slope_error_differs_from_the_model_based_one() -> None:
    """A guard against a silent no-op."""

    assert abs(
        _by_name(_fit(cov_type="jackknife"), "bse", "x") - STATA["se_oim"]
    ) > 1e-4


def test_the_rescaling_still_applies_on_the_backend_path() -> None:
    """THE OTHER SIDE OF THE FIX: the delta-method conversion must remain for the ordinary (non-resampling) fit,
    where the covariance really does live on the alpha scale. The oim dispersion error is the check."""

    assert _by_name(_fit(), "bse", "/lnalpha") == pytest.approx(
        float(np.sqrt(0.78250165)), abs=1e-4
    )
