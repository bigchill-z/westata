"""``tmodel()`` on the treatment model: ``logit`` works, ``probit`` is refused with a reason.

Stata's ``teffects`` lets the treatment model be a logit (default), a probit, or a heteroskedastic
probit. MEASURED on StataNow 19.5 (1200 rows, two covariates):

    teffects ipw (y) (tr x1 x2)              ATE 2.1027260565   se 0.0615218905
    teffects ipw (y) (tr x1 x2, probit)      ATE 2.1007650523   se 0.0614311268
    teffects aipw (y x1 x2) (tr x1 x2)       ATE 2.0791913367   se 0.0615843708
    teffects aipw (y x1 x2) (tr x1 x2, probit)  ATE 2.0798650397   se 0.0614830799

Close but NOT interchangeable, which is why the link has to travel into the information matrix rather
than only into the propensity values.

STATE OF THIS WORK: the probit plumbing is derived and in place -- ``_LogitPropensity`` fits it by
Newton with the TRUE Hessian ``phi^2/(Phi(1-Phi))`` (coefficients match statsmodels to 4e-16), and
``_moments`` carries the probit score, so the Hajek ATE is exact (2.1007650523 against Stata's
2.1007650523). What is NOT done is ``_jacobian``'s ``[beta, mean]`` cross blocks: the ipw probit
standard error is still ~6% off. Publishing that would be a visibly wrong number, so
``tmodel="probit"`` is REFUSED with a message that states exactly how far the work got.

The refusal is the deliverable here: it replaces a silently-unavailable feature with an honest one,
and it records what remains for whoever picks it up.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError

#: StataNow 19.5.
STATA_LOGIT_ATE = (2.1027260565, 0.0615218905)
STATA_AIPW_LOGIT_ATE = (2.0791913367, 0.0615843708)


def _frame(seed: int = 9901) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 1200
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    probability = 1.0 / (1.0 + np.exp(-(-0.2 + 0.8 * x1 + 0.3 * x2)))
    treated = (rng.uniform(size=n) < probability).astype(float)
    y = 1.0 + 2.0 * treated + 0.5 * x1 + 0.3 * x2 + rng.normal(size=n)
    return pd.DataFrame({"y": y, "tr": treated, "x1": x1, "x2": x2})


def test_the_default_treatment_model_is_the_logit() -> None:
    """The default must not move: this is the value Stata reports with no `tmodel()`."""

    model = ws.IPW.from_variables("y", "tr", _frame(), covariates=["x1", "x2"])
    assert model._tmodel == "logit"
    result = model.fit()
    assert float(result.estimate) == pytest.approx(STATA_LOGIT_ATE[0], rel=1e-9)
    assert float(result.std_err) == pytest.approx(STATA_LOGIT_ATE[1], rel=1e-9)


def test_aipw_default_is_also_the_logit() -> None:
    result = ws.AIPW.from_variables("y", "tr", _frame(), covariates=["x1", "x2"]).fit()
    assert float(result.estimate) == pytest.approx(STATA_AIPW_LOGIT_ATE[0], rel=1e-9)
    assert float(result.std_err) == pytest.approx(STATA_AIPW_LOGIT_ATE[1], rel=1e-9)


def test_passing_logit_explicitly_is_the_default() -> None:
    frame = _frame()
    default = np.asarray(
        ws.IPW.from_variables("y", "tr", frame, covariates=["x1", "x2"]).fit().estimate
    )
    explicit = np.asarray(
        ws.IPW.from_variables(
            "y", "tr", frame, covariates=["x1", "x2"], tmodel="logit"
        ).fit().estimate
    )
    np.testing.assert_allclose(explicit, default, rtol=1e-14)


@pytest.mark.parametrize("cls", [ws.IPW, ws.AIPW], ids=["ipw", "aipw"])
def test_probit_is_refused_with_a_reason_that_states_the_progress(cls) -> None:
    """It is refused EAGERLY, at construction, and the message is specific.

    The message must say how far the work got, not merely "not implemented" -- a later reader has to
    know that the point estimator is already exact and only the Jacobian's cross blocks are missing.
    """

    with pytest.raises(UnsupportedError) as info:
        cls.from_variables(
            "y", "tr", _frame(), covariates=["x1", "x2"], tmodel="probit"
        )
    message = str(info.value)
    assert "probit" in message
    assert "Jacobian" in message or "cross block" in message


def test_hetprobit_is_refused_too() -> None:
    """A different model (its own variance equation), not a spelling of probit."""

    with pytest.raises(UnsupportedError, match="tmodel"):
        ws.IPW.from_variables(
            "y", "tr", _frame(), covariates=["x1", "x2"], tmodel="hetprobit"
        )


def test_a_bogus_tmodel_is_refused() -> None:
    with pytest.raises(UnsupportedError, match="tmodel"):
        ws.IPW.from_variables(
            "y", "tr", _frame(), covariates=["x1", "x2"], tmodel="cloglog"
        )


def test_the_probit_machinery_itself_is_sound() -> None:
    """The probit PROPENSITY fit is correct even though the estimator refuses it.

    MEASURED: its coefficients match statsmodels' Probit to 4e-16 on this data. Pinning it here means
    a later round can finish the Jacobian without re-deriving the model.
    """

    statsmodels = pytest.importorskip("statsmodels.api")
    from westata.estimators.treatreg_effects import _LogitPropensity

    frame = _frame()
    x = frame[["x1", "x2"]].to_numpy(float)
    design = np.column_stack([np.ones(len(frame)), x])
    model = _LogitPropensity(x, frame["tr"].to_numpy(float), command="t", link="probit")
    reference = statsmodels.Probit(frame["tr"].to_numpy(float), design).fit(disp=0).params
    np.testing.assert_allclose(model.beta, reference, rtol=1e-10, atol=1e-12)
