"""``xtreg ..., mle vce(oim)``: the default's own name was being refused.

``xtreg.sthlp:209`` lists ``vce(oim)`` among the MLE options, and MEASURED on StataNow 19.5 the two
spellings are identical::

    xtreg y x, mle              se 0.0356278639
    xtreg y x, mle vce(oim)     se 0.0356278639

THE DEFECT: the acceptance whitelist was ``(None, "", "nonrobust", "unadjusted")`` -- which omitted
``oim``. So asking for the DEFAULT BY NAME raised

    "xtreg, mle: Stata's mle estimator does not accept a robust or clustered VCE"

a refusal of something Stata treats as the baseline.

THE SAME MEASUREMENT ALSO REFUTED the rest of that message. ``vce(robust)`` IS accepted by Stata here and
gives a DIFFERENT number::

    xtreg y x, mle vce(robust)   se 0.0332890022

so the old claim "does not accept a robust VCE" was simply wrong. This implementation still has no robust
sandwich for the random-effects MLE, so that request is refused -- but now with a reason that states the
real situation instead of denying Stata supports it.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError

#: StataNow 19.5.
STATA_B = 0.5561310604
STATA_SE_DEFAULT = 0.0356278639
#: Stata's `vce(robust)`, which this implementation does not provide.
STATA_SE_ROBUST = 0.0332890022


def _frame(seed: int = 7711) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    panels, periods = 40, 6
    entity = np.repeat(np.arange(panels), periods)
    time = np.tile(np.arange(1, periods + 1), panels)
    x = rng.normal(size=entity.size)
    effect = np.repeat(rng.normal(size=panels), periods) * 0.7
    y = 1.0 + 0.6 * x + effect + rng.normal(size=entity.size) * 0.5
    return pd.DataFrame({"y": y, "x": x, "e": entity, "t": time})


def _model():
    return ws.PanelRegressMLE.from_formula(
        "y ~ x", _frame(), entity="e", time="t"
    )


def _se(result, name: str = "x") -> float:
    names = [str(n) for n in result.param_names]
    return float(np.sqrt(np.diag(np.asarray(result.cov_params())))[names.index(name)])


def test_vce_oim_is_accepted() -> None:
    """The regression: this used to raise ConsistencyError."""

    result = _model().fit(cov_type="oim")
    assert np.isfinite(_se(result))


def test_vce_oim_equals_the_default() -> None:
    """`oim` is the NAME of the default, so the two must be bit-identical, not merely close."""

    default = _model().fit()
    explicit = _model().fit(cov_type="oim")
    np.testing.assert_allclose(
        np.asarray(default.cov_params(), dtype=float),
        np.asarray(explicit.cov_params(), dtype=float),
        rtol=0.0,
        atol=0.0,
    )


def test_the_coefficient_matches_stata() -> None:
    result = _model().fit(cov_type="oim")
    names = [str(n) for n in result.param_names]
    values = np.asarray(result.params, dtype=float)
    assert float(values[names.index("x")]) == pytest.approx(STATA_B, rel=1e-7)


def test_the_default_standard_error_is_close_to_stata() -> None:
    """0.008% apart: the random-effects MLE has its own numerical residual, pinned as a known gap."""

    assert _se(_model().fit()) == pytest.approx(STATA_SE_DEFAULT, rel=1e-3)


def test_vce_robust_is_refused_with_an_honest_reason() -> None:
    """Stata DOES accept it (0.0332890022), so the message must say the sandwich is missing here rather
    than claim Stata refuses it -- which is what it used to say and what the measurement refuted."""

    with pytest.raises(ConsistencyError) as excinfo:
        _model().fit(cov_type="robust")
    message = str(excinfo.value)
    assert "does accept" in message, message
    assert "robust sandwich" in message, message


def test_an_unknown_cov_type_is_refused() -> None:
    with pytest.raises(ConsistencyError, match="oim"):
        _model().fit(cov_type="jackknife")
