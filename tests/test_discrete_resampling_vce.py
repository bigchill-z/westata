"""``vce(jackknife)`` / ``vce(bootstrap)`` for the discrete family: implemented by REFITTING.

The audit marked these `❌` in five places, and the refusal message was explicit about why: a resampled
variance needs the ESTIMATION FRAME to refit from, and a nonlinear fit has already reduced the data to a
design matrix. That was a correct diagnosis of the obstacle and an incorrect conclusion about whether it
could be removed -- `from_formula` already HAS the frame, so it is stored on the instance and the refits are
run from it.

MEASURED on StataNow 19.5 (``logit y x``, 300 rows, analytic se .1483016):

    vce(jackknife)   .1475543        ours .1475542        agreement 7e-8
    vce(bootstrap)   .1545244        ours .1404807

and the POINT ESTIMATE is .8427309 in every case, which is what makes these variance options rather than
different estimators.

JACKKNIFE MATCHES TO 7e-8. That is not a coincidence: leave-one-out is deterministic, so there is exactly
one answer and both implementations compute it. The (n-1)/n scaling on the centred replicates is what makes
it land.

BOOTSTRAP CANNOT MATCH, and the test does not pretend otherwise: Stata draws from the current random seed
with its own default replication count, so an exact agreement is not a meaningful target. Ours uses a FIXED
seed and 200 replicates so the value is reproducible; the test checks that it is close to the analytic
figure, that it differs from it, and that two runs agree with each other.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"analytic": 0.1483016, "jackknife": 0.1475543, "bootstrap": 0.1545244}
POINT = 0.8427309


def _frame(seed: int = 4401, n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    probability = 1.0 / (1.0 + np.exp(-(0.3 + 0.8 * x)))
    y = (rng.random(n) < probability).astype(float)
    return pd.DataFrame({"y": y, "x": x})


def _fit(cov_type=None):
    model = ws.Logit.from_formula("y ~ x", _frame())
    return model.fit() if cov_type is None else model.fit(cov_type=cov_type)


def _slope_se(fitted) -> float:
    names = [str(name) for name in fitted.param_names]
    return float(np.asarray(fitted.bse, dtype=float)[names.index("x")])


def test_the_analytic_vce_is_unchanged() -> None:
    assert _slope_se(_fit()) == pytest.approx(STATA["analytic"], abs=5e-7)


def test_jackknife_matches_stata() -> None:
    """7e-8 agreement -- leave-one-out is deterministic, so there is one right answer."""

    assert _slope_se(_fit("jackknife")) == pytest.approx(STATA["jackknife"], abs=1e-6)


def test_bootstrap_is_close_to_the_analytic_figure() -> None:
    """Not exact by construction: Stata seeds from its own state. The check is that it lands in the same
    neighbourhood and differs from the analytic value."""

    produced = _slope_se(_fit("bootstrap"))
    assert produced == pytest.approx(STATA["analytic"], rel=0.15)
    assert produced != pytest.approx(STATA["analytic"], rel=1e-4)


def test_bootstrap_is_reproducible() -> None:
    """A VCE a caller cannot reproduce is not usable, so the implementation seeds internally."""

    assert _slope_se(_fit("bootstrap")) == pytest.approx(_slope_se(_fit("bootstrap")), abs=1e-12)


def test_the_point_estimate_is_identical_under_all_three() -> None:
    """THE PROPERTY THAT MAKES THESE VCEs. If a resampling option moved the estimate it would be a different
    estimator, and Stata reports the same coefficient in all three."""

    estimates = [
        np.asarray(_fit(cov_type).params, dtype=float) for cov_type in (None, "jackknife", "bootstrap")
    ]
    for other in estimates[1:]:
        np.testing.assert_allclose(other, estimates[0], rtol=1e-12)
    names = [str(name) for name in _fit().param_names]
    assert float(estimates[0][names.index("x")]) == pytest.approx(POINT, abs=5e-7)


def test_the_resampled_variance_differs_from_the_analytic_one() -> None:
    """Otherwise the option would be accepted but do nothing."""

    analytic = _slope_se(_fit())
    jackknife = _slope_se(_fit("jackknife"))
    assert jackknife != pytest.approx(analytic, rel=1e-5)


def test_an_array_built_model_refuses_with_a_useful_message() -> None:
    """The frame is what the refits run on. A model built from a design matrix has none, and the message
    must say so rather than fail later inside a refit."""

    frame = _frame()
    X = np.column_stack([np.ones(len(frame)), frame["x"].to_numpy(float)])
    y = frame["y"].to_numpy(float)
    model = ws.Logit(y, X, param_names=["_cons", "x"])
    with pytest.raises(Exception, match="estimation frame"):
        model.fit(cov_type="jackknife")


def test_the_supported_cov_types_still_work() -> None:
    """Adding a branch must not disturb the existing ones."""

    for cov_type in (None, "robust", "oim"):
        assert np.isfinite(_slope_se(_fit(cov_type))), cov_type
