"""``ivregress ..., vce(bootstrap / jackknife)``: real Stata options, refused with the structural reason.

Section 4.5 recorded ``vce(bootstrap/jackknife)`` as missing for IV. It is not implemented this round either, but it is
no longer silent: both are refused with a message that says Stata supports them and names what is missing here.

MEASURED on StataNow 19.5 (``ivregress 2sls y x (w = z1 z2)``, 400 rows)::

    default      se (.0606058, .05468, .0473893)
    jackknife    se (.0627105, .0563635, .047795)
    bootstrap    se (.0643675, .0561685, .0439234)

The coefficients never move; only the standard errors do, as a resampled VCE should.

WHY IT IS NOT DONE: a resampled VCE has to re-run the ESTIMATOR on each resample, and this package's resampling
machinery (`estimators/resample.py`) takes a design matrix and a response -- enough for OLS and for ``areg``, not enough
to rebuild the instrument set. That is a different capability, not a flag.

The value of this round is that the refusal is now informative. Before, ``cov_type="bootstrap"`` fell through to the
generic cov_type resolver and reported an unknown spelling for an option Stata honours.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, in this package's parameter order (Intercept, x, w).
STATA_DEFAULT_SE = [0.0473893, 0.05468, 0.0606058]


def _frame(seed: int = 4401, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    z1 = rng.normal(size=n)
    z2 = rng.normal(size=n)
    u = rng.normal(size=n)
    w = 0.4 * x + 0.3 * u + 0.7 * z1 + 0.4 * z2
    y = 1.0 + 0.5 * w + 0.3 * x + u
    return pd.DataFrame({"y": y, "w": w, "x": x, "z1": z1, "z2": z2})


def _model(cls=ws.IV2SLS):
    return cls.from_formula("y ~ 1 + x + [w ~ z1 + z2]", _frame())


@pytest.mark.parametrize("cov_type", ["jackknife", "bootstrap"])
@pytest.mark.parametrize("cls", [ws.IV2SLS, ws.IVLIML, ws.IVGMM])
def test_the_request_is_refused(cls, cov_type: str) -> None:
    """All three IV estimators pass through the same fit, so all three must refuse."""

    with pytest.raises(Exception, match="not available"):
        _model(cls).fit(cov_type=cov_type)


@pytest.mark.parametrize("cov_type", ["jackknife", "bootstrap"])
def test_the_message_says_stata_supports_it(cov_type: str) -> None:
    """The distinction that matters: this is OUR gap, not an invalid request."""

    with pytest.raises(Exception) as captured:
        _model().fit(cov_type=cov_type)
    assert "Stata supports it" in str(captured.value)


@pytest.mark.parametrize("cov_type", ["jackknife", "bootstrap"])
def test_the_message_names_the_missing_capability(cov_type: str) -> None:
    with pytest.raises(Exception) as captured:
        _model().fit(cov_type=cov_type)
    message = str(captured.value)
    # The wording names the resampling machinery and the IV estimator, not the word "instrument" -- the point is
    # that the ESTIMATOR has to be re-run, which is what this package's design-plus-response resampler cannot do.
    assert "resampl" in message
    assert "IV estimator" in message
    assert "linear estimators" in message


@pytest.mark.parametrize("cov_type", ["jackknife", "bootstrap"])
def test_the_message_offers_an_alternative(cov_type: str) -> None:
    with pytest.raises(Exception) as captured:
        _model().fit(cov_type=cov_type)
    assert "vce(robust)" in str(captured.value)


def test_the_default_standard_error_matches_stata() -> None:
    """The fixture guard: without it the refusal could be about different data than the numbers quoted."""

    produced = np.sqrt(
        np.diag(np.asarray(_model().fit().cov_params(), dtype=float))
    )
    for got, want in zip(produced, STATA_DEFAULT_SE):
        assert got == pytest.approx(want, abs=5e-7)


def test_the_supported_cov_types_still_work() -> None:
    for cov_type in ("nonrobust", "robust", "HC0", "HC1"):
        fitted = _model().fit(cov_type=cov_type)
        assert np.all(np.isfinite(np.asarray(fitted.cov_params(), dtype=float)))


def test_a_genuinely_unknown_cov_type_is_distinguishable() -> None:
    """An invented spelling must not be reported as "Stata supports it"."""

    with pytest.raises(Exception) as captured:
        _model().fit(cov_type="not_a_real_vce")
    assert "Stata supports it" not in str(captured.value)
