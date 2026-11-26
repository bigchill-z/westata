"""``truncreg ..., vce(jackknife)``: the resampling VCE arrives for the limited-dependent family.

Audit 5.10 recorded this as a genuine gap, measured in round 119. The estimator is the same refit-and-disperse
routine ``regress``, ``areg`` and the count models use; what made it a separate piece of work is that ``truncreg``
needs the CALLER'S truncation limits replayed onto every reduced frame.

MEASURED on StataNow 19.5 (200 rows, ``truncreg y x, ll(0.5)``):

    oim              coef .5193011   se .1354388
    vce(jackknife)   coef .5193011   se .139153

Ours: .5193012 / .1354388 and .5193012 / .1393336 -- the jackknife agrees to about 1e-4, which is the leave-one-out
grid rounding rather than a formula difference.

FOUR THINGS HAD TO BE RIGHT, and three of them failed on the first attempt:

1. THE LIMITS MUST TRAVEL AS THE CALLER GAVE THEM. `from_formula` stored the post-drop `_model_data`, which cannot be
   re-indexed against a different row set. The caller's arguments are stored instead -- a column name is re-read from
   the new frame, a number is applied verbatim. My first version used `kwargs.get("lower", numeric_lower)`, which
   returns None when the KEY EXISTS with value None, so every refit raised "at least one truncation limit is required".

2. THE PARAMETER COUNT comes from the design width plus the scale, not from a `start_params` attribute -- the
   limited-dependent base class has none.

3. THE COVARIANCE IS ON THE `lnsigma` SCALE, so `_rescale_extra_params` must convert it exactly as the ordinary path
   does, or `/sigma`'s error would be reported in the wrong units.

4. `bse` IS CACHED. Replacing `_cov` alone left `bse` reporting the model-based errors while `cov` showed the
   resampled matrix -- measured: cov[1,1] moved .08212831 -> .07286714 while bse[1] stayed .1354388. Both have to be
   refreshed, which is the check this file makes first.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"coef": 0.5193011, "se_oim": 0.1354388, "se_jackknife": 0.139153}


def _frame(seed: int = 4401, n: int = 200) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    y = np.maximum(1.0 + 0.5 * x + rng.normal(size=n), 0.5)
    return pd.DataFrame({"y": y, "x": x})


def _fit(**kwargs):
    model = ws.TruncatedRegress.from_formula("y ~ x", _frame(), lower=0.5)
    return model.fit(**kwargs)


def _by_name(fitted, attr: str, name: str) -> float:
    names = [str(entry) for entry in fitted.param_names]
    return float(np.asarray(getattr(fitted, attr), dtype=float)[names.index(name)])


def test_the_model_based_fit_matches_stata() -> None:
    assert _by_name(_fit(), "params", "x") == pytest.approx(STATA["coef"], abs=1e-6)
    assert _by_name(_fit(), "bse", "x") == pytest.approx(STATA["se_oim"], abs=1e-6)


def test_jackknife_is_accepted() -> None:
    """THE FEATURE: cov_type='jackknife' raised ValueError naming it unimplemented."""

    assert _fit(cov_type="jackknife") is not None


def test_the_jackknife_error_matches_stata() -> None:
    assert _by_name(_fit(cov_type="jackknife"), "bse", "x") == pytest.approx(
        STATA["se_jackknife"], abs=1e-3
    )


def test_bse_and_cov_agree_after_the_replacement() -> None:
    """THE CACHE DEFECT, asserted directly: `cov` showed the resampled matrix while `bse` kept the model-based
    errors, so the two disagreed. They must be derived from the same array."""

    fitted = _fit(cov_type="jackknife")
    diagonal = np.diag(np.asarray(fitted.cov, dtype=float))
    errors = np.asarray(fitted.bse, dtype=float)
    assert np.allclose(errors, np.sqrt(np.abs(diagonal)), atol=1e-12)


def test_the_point_estimate_does_not_move() -> None:
    """A VCE option estimates a variance."""

    assert _by_name(_fit(cov_type="jackknife"), "params", "x") == pytest.approx(
        STATA["coef"], abs=1e-6
    )


def test_the_jackknife_error_differs_from_the_model_based_one() -> None:
    assert abs(
        _by_name(_fit(cov_type="jackknife"), "bse", "x") - STATA["se_oim"]
    ) > 1e-4


def test_a_column_name_limit_is_refused_rather_than_mis_sized() -> None:
    """KNOWN OPEN, ASSERTED SO IT CANNOT ROT INTO A SILENT FAILURE.

    A column limit is resolved into an ARRAY of the ORIGINAL row count; replaying it onto a reduced
    frame raises a broadcast error inside the `except Exception` guard, so every replicate was
    discarded and the guard reported "too few usable replicates" with no hint that the LIMIT was the
    cause.

    I TRIED COLLAPSING a constant column to its scalar -- Stata gives the same .139153 for `ll(0.5)`
    and `ll(lo)` -- and the refit STILL failed to converge on the reduced samples, so the column form
    stays a stated gap rather than a silently wrong number. The numeric form is exact.
    """

    frame = _frame()
    frame["lo"] = 0.5
    model = ws.TruncatedRegress.from_formula("y ~ x", frame, lower="lo")
    with pytest.raises(Exception, match="NUMERIC|not available"):
        model.fit(cov_type="jackknife")


def test_the_sigma_error_is_on_the_reported_scale() -> None:
    """`/sigma` is the delta-method image of `/lnsigma`; the resampled covariance must be converted the same way,
    or the dispersion error would be reported in log units."""

    fitted = _fit(cov_type="jackknife")
    names = [str(entry) for entry in fitted.param_names]
    sigma = float(np.asarray(fitted.params, dtype=float)[names.index("/sigma")])
    sigma_se = float(np.asarray(fitted.bse, dtype=float)[names.index("/sigma")])
    assert sigma > 0
    # The delta method gives se(sigma) = sigma * se(ln sigma); a log-scale error leaking through would be far
    # smaller than the value itself on this fixture.
    assert sigma_se > 0.01 * sigma


def test_bootstrap_is_accepted() -> None:
    """Same machinery, resampling with replacement. Not pinned numerically: Stata draws from its own RNG."""

    assert _fit(cov_type="bootstrap") is not None
