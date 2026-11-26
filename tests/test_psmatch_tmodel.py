"""``teffects psmatch ..., tmodel()``: the parameter existed and reached only the printed header.

Audit 8.3 recorded ``tmodel(logit/probit/hetprobit)`` as missing. It was worse than missing:
``TreatmentEffectsPsmatch`` already carried a ``treatment_model`` class attribute used in exactly one place -- the
"Treatment model: ..." line of the summary. The propensity-score fit was hard-coded to ``Logit``, so
``tmodel(probit)`` would have printed "Treatment model: probit" over a logit result.

MEASURED on StataNow 19.5 (400 rows):

    teffects psmatch (y) (t x1 x2, logit), ate      ATE .60394404
    teffects psmatch (y) (t x1 x2, probit), ate     ATE .58954222

2.4% apart, so this is not a cosmetic switch.

OURS: .60394404 with logit and .58954222 with probit -- both exact.

THE FAILURE MODE THIS FILE GUARDS AGAINST is a HEADER THAT LIES. A test checking only that the parameter is accepted,
or only the printed label, would pass on the old code; the assertion that catches it is that the ATE CHANGES.

``hetprobit`` is refused rather than accepted: this package has no heteroskedastic probit, and Stata's ``tmodel``
offering it is a reason to say so, not to treat every spelling as available.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"logit": 0.60394404, "probit": 0.58954222}


def _frame(seed: int = 4401, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    t = (rng.random(n) < 1.0 / (1.0 + np.exp(-(0.2 + 0.6 * x1 - 0.3 * x2)))).astype(
        float
    )
    y = 1.0 + 0.5 * t + 0.4 * x1 + 0.2 * x2 + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x1": x1, "x2": x2, "t": t})


def _ate(**kwargs) -> float:
    frame = _frame()
    return float(
        ws.TreatmentEffectsPsmatch(
            frame["y"], frame["t"], frame[["x1", "x2"]], **kwargs
        ).fit().ate
    )


def test_the_logit_ate_matches_stata() -> None:
    assert _ate() == pytest.approx(STATA["logit"], abs=1e-8)


def test_probit_is_accepted() -> None:
    """THE FEATURE: the constructor had no way to select the treatment-equation estimator."""

    assert _ate(treatment_model="probit") is not None


def test_the_probit_ate_matches_stata() -> None:
    assert _ate(treatment_model="probit") == pytest.approx(STATA["probit"], abs=1e-8)


def test_the_treatment_model_changes_the_estimate() -> None:
    """THE ASSERTION THAT CATCHES A HEADER-ONLY PARAMETER. The old code accepted nothing but logit, and its printed
    label came from a class attribute -- so "accepted" and "documented" were both true while the number never moved."""

    assert abs(_ate(treatment_model="probit") - STATA["logit"]) > 1e-3


def test_the_default_is_logit() -> None:
    """MEASURED: Stata's default treatment model is logit, and the default call must reproduce that arm exactly."""

    assert _ate() == _ate(treatment_model="logit")


def test_hetprobit_is_refused() -> None:
    """Stata offers it; this package has no heteroskedastic probit. Refusing is honest, and accepting it would
    silently fall back to logit or probit under a different label."""

    with pytest.raises(Exception, match="tmodel|not implemented"):
        _ate(treatment_model="hetprobit")


def test_an_unknown_treatment_model_is_refused() -> None:
    with pytest.raises(Exception, match="tmodel|not implemented"):
        _ate(treatment_model="nonsense")


def test_the_two_models_are_close_but_distinct() -> None:
    """Both estimators fit the same treatment equation, so the ATEs are within a few percent -- a guard that neither
    path silently returns the other's number."""

    difference = abs(_ate(treatment_model="probit") - STATA["logit"])
    assert 1e-3 < difference < 0.1
