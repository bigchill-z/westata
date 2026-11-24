"""``poisson offset()/exposure()`` work already; ``logit vce(opg)`` does not, and says so.

Two audit rows in the discrete family were re-measured this round.

**`poisson offset()/exposure()` -- ALREADY IMPLEMENTED.** The audit recorded them as missing with
``discrete.py:934-936`` as evidence. Measured: both are accepted and publish the right macro::

    poisson y x, exposure(expo)   b = 0.3272092, 0.52932461   e(offset) = "ln(expo)"
    poisson y x, offset(off)      b = 0.3272092, 0.52932461   e(offset) = "off"

and both move the estimate off the unexposed fit (0.54219431, 0.48637227). The row was stale.

**``vce(opg)`` -- genuinely unimplemented, and REFUSED rather than approximated.** MEASURED on
StataNow 19.5 with ``logit y x`` (400 rows; Stata prints ``(x, _cons)``)::

    oim      se = 0.1228859964, 0.1068823169
    robust   se = 0.1308673578, 0.1061954349
    opg      se = 0.1159618909, 0.1080107371

The textbook outer product of gradients -- ``B (sum_i s_i s_i') B`` with no small-sample factor, built
from ``score_obs`` -- gives 0.13070367 for the slope and 0.10606261 for the constant (in the
package's ``(Intercept, x)`` order). That is LARGER than Stata's slope standard error and SMALLER for
the constant, so the gap is not a single factor: Stata scores something other than the plain
per-observation log-likelihood gradient. Reporting the textbook number under an ``opg`` label would
print a figure Stata never produces.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError

STATA_OPG_SE = {"x": 0.1159618909, "_cons": 0.1080107371}
STATA_OIM_SE = {"x": 0.1228859964, "_cons": 0.1068823169}
STATA_ROBUST_SE = {"x": 0.1308673578, "_cons": 0.1061954349}


def _counts_frame(seed: int = 1709) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 400
    x = rng.normal(size=n)
    exposure = rng.uniform(0.5, 2.0, size=n)
    mu = np.exp(0.3 + 0.5 * x) * exposure
    y = rng.poisson(mu).astype(float)
    return pd.DataFrame({"y": y, "x": x, "expo": exposure, "off": np.log(exposure)})


def _binary_frame(seed: int = 1709) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 400
    x = rng.normal(size=n)
    y = (rng.uniform(size=n) < 1.0 / (1.0 + np.exp(-(0.3 + 0.7 * x)))).astype(float)
    return pd.DataFrame({"y": y, "x": x})


def _se_by_name(result) -> dict[str, float]:
    errors = np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))
    return {str(n): float(v) for n, v in zip(result.param_names, errors)}


# ------------------------------------------------------- poisson offset/exposure
def test_poisson_exposure_is_accepted_and_publishes_ln() -> None:
    """``e(offset)`` reports ``ln(exposure)`` because the log is what enters the predictor."""

    result = ws.Poisson.from_formula("y ~ x", _counts_frame(), exposure="expo").fit()
    assert result.e["offset"] == "ln(expo)"


def test_poisson_offset_is_accepted_and_publishes_the_name() -> None:
    result = ws.Poisson.from_formula("y ~ x", _counts_frame(), offset="off").fit()
    assert result.e["offset"] == "off"


def test_poisson_exposure_and_offset_give_the_same_fit() -> None:
    """``offset(log(expo))`` and ``exposure(expo)`` shift the index identically."""

    frame = _counts_frame()
    by_exposure = np.asarray(
        ws.Poisson.from_formula("y ~ x", frame, exposure="expo").fit().params, dtype=float
    )
    by_offset = np.asarray(
        ws.Poisson.from_formula("y ~ x", frame, offset="off").fit().params, dtype=float
    )
    np.testing.assert_allclose(by_offset, by_exposure, rtol=1e-12)


def test_poisson_exposure_changes_the_estimate() -> None:
    """A guard: if the option were ignored the two fits would coincide."""

    frame = _counts_frame()
    plain = np.asarray(ws.Poisson.from_formula("y ~ x", frame).fit().params, dtype=float)
    exposed = np.asarray(
        ws.Poisson.from_formula("y ~ x", frame, exposure="expo").fit().params, dtype=float
    )
    assert np.max(np.abs(plain - exposed)) > 1e-3


def test_an_unweighted_poisson_has_no_offset_macro() -> None:
    """Measured: Stata leaves ``e(offset)`` ABSENT rather than writing an empty string."""

    result = ws.Poisson.from_formula("y ~ x", _counts_frame()).fit()
    assert "offset" not in result.e


def test_exposure_and_offset_cannot_be_combined() -> None:
    with pytest.raises(Exception, match="exposure|offset"):
        ws.Poisson.from_formula(
            "y ~ x", _counts_frame(), exposure="expo", offset="off"
        ).fit()


# --------------------------------------------------------------- logit vce(opg)
def test_the_three_vces_still_match_stata() -> None:
    """oim and robust are exact; this pins them so the opg work cannot disturb them."""

    frame = _binary_frame()
    # The package names the constant `Intercept`; Stata spells it `_cons`. Compare BY NAME.
    for cov_type, expected in (
        ("nonrobust", STATA_OIM_SE),
        ("robust", STATA_ROBUST_SE),
    ):
        values = _se_by_name(ws.Logit.from_formula("y ~ x", frame).fit(cov_type=cov_type))
        for stata_name, target in expected.items():
            name = "Intercept" if stata_name == "_cons" else stata_name
            assert values[name] == pytest.approx(target, rel=1e-8), (cov_type, stata_name)


def test_opg_is_now_implemented_and_matches_stata() -> None:
    """SUPERSEDED REFUSAL: `opg` used to raise here, and now reproduces Stata.

    The estimator turned out to be ``(sum_i s_i s_i')^{-1}`` -- the INVERSE of the outer product,
    not a sandwich around it -- which is what the opposite-direction discrepancy was pointing at.
    See ``tests/test_discrete_opg.py`` for the full family coverage.
    """

    values = _se_by_name(ws.Logit.from_formula("y ~ x", _binary_frame()).fit(cov_type="opg"))
    assert values["x"] == pytest.approx(0.1159618909, rel=1e-8)
    assert values["Intercept"] == pytest.approx(0.1080107371, rel=1e-8)


def test_hc0_and_hc1_remain_available() -> None:
    """`opg` being refused must not have narrowed the supported set."""

    frame = _binary_frame()
    for cov_type in ("hc0", "hc1"):
        result = ws.Logit.from_formula("y ~ x", frame).fit(cov_type=cov_type)
        assert np.all(np.isfinite(np.diag(np.asarray(result.cov_params(), dtype=float))))


def test_an_unknown_cov_type_is_still_rejected() -> None:
    """CHANGED BY ROUND 235. This used `bootstrap` as its "unknown" value, but bootstrap is a REAL Stata option that
    this package cannot provide -- it now gets its own message explaining why. A genuinely unknown spelling still
    falls through to the generic branch, which is what this test is about.
    """

    with pytest.raises(ValueError, match="cov_type"):
        ws.Logit.from_formula("y ~ x", _binary_frame()).fit(cov_type="not_a_real_vce")


def test_a_resampling_cov_type_is_implemented_for_a_formula_model() -> None:
    """This used to assert a REFUSAL. The refusal was correct about the obstacle -- a resampled VCE
    needs the estimation frame -- and wrong about whether it could be removed: `from_formula` already
    has the frame, so it is stored on the instance and the refits run from it.

    Both kinds are covered in depth by tests/test_discrete_resampling_vce.py; this file only records
    that the offset path reaches them too.
    """

    frame = _binary_frame()
    model = ws.Logit.from_formula("y ~ x", frame)
    plain = float(np.asarray(model.fit().bse, dtype=float)[-1])
    for cov_type in ("jackknife", "bootstrap"):
        resampled = float(np.asarray(model.fit(cov_type=cov_type).bse, dtype=float)[-1])
        assert np.isfinite(resampled)
        assert resampled != pytest.approx(plain, rel=1e-5)
