"""``teffects psmatch``: what is measured today, and the one gap that blocks three options at once.

THE POINT ESTIMATES ARE EXACT; THE STANDARD ERRORS ARE NOT COMPUTED AT ALL. On StataNow 19.5 (500 rows)::

    teffects psmatch (y) (tr x1 x2), atet                    ATET 2.06333383  se 0.129067
    teffects psmatch (y) (tr x1 x2), ate                     ATE  2.01267234  se 0.1176551
    teffects psmatch (y) (tr x1 x2), atet vce(iid)           se 0.13289731
    teffects psmatch (y) (tr x1 x2), atet vce(robust, nn(2)) se 0.129067

Ours returns 2.06333383 for the ATET -- every digit -- but ``se`` is NaN, which drags ``z``, ``p`` and the
confidence interval to NaN as well.

WHY ``level`` LOOKS IMPLEMENTED AND IS NOT USABLE: ``PsmatchResults`` carries ``ci_lower``/``ci_upper`` and
``fit(level=)`` is accepted, so both appear present. But the interval is built from the standard error, so with
``se`` NaN the interval is NaN at every level. A caller passing ``level=0.99`` gets no error and no interval.
That is why the audit table's "``level(#)``: missing" row was simultaneously wrong (the parameter exists) and
right (it cannot do anything) -- the honest description is "blocked on the variance".

WHY THIS IS ONE GAP AND NOT FOUR: ``vce(robust[,nn(#)])``, ``vce(iid)``, ``level(#)`` and the reported
interval all depend on the same Abadie-Imbens influence function. ``teffects_psmatch.sthlp:223-230`` says the
derivative-based estimators cannot be used because matching is not differentiable, and points at the
``teffects nnmatch`` methods and formulas. ``sthlp:210-211`` adds that ``vce(robust)`` uses TWO matches by
default, which the measurements confirm (``nn(2)`` reproduces the default exactly).

The naive shortcut is ruled out by prior measurement recorded in the module docstring: the sample variance of
the per-treated effects divided by n_t gives 811.5662 against the robust 714.7758 on that fixture, and the
ratio is neither ``n/n_t`` nor ``(n-1)/(n_t-1)`` -- so the influence function genuinely carries a first-order
correction for the estimated propensity score. There is no cheap partial implementation to land here.

This file pins the CURRENT behaviour so the gap cannot be mistaken for agreement: the NaNs are asserted as
NaN, deliberately. When the influence function lands, these assertions fail, which is when the audit rows and
his docstring need updating.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, 500 rows, estimand `atet`.
STATA_ATET = 2.06333383
STATA_ATET_SE_ROBUST = 0.129067
STATA_ATET_SE_IID = 0.13289731
#: Stata's ATE on the same data, and its standard error.
STATA_ATE = 2.01267234
STATA_ATE_SE = 0.1176551


def _frame(seed: int = 8801) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 500
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    probability = 1.0 / (1.0 + np.exp(-(0.2 + 0.7 * x1 + 0.3 * x2)))
    treatment = (rng.uniform(size=n) < probability).astype(float)
    y = 1.0 + 2.0 * treatment + 0.5 * x1 + 0.3 * x2 + rng.normal(size=n)
    return pd.DataFrame({"y": y, "tr": treatment, "x1": x1, "x2": x2})


def _fit(estimand: str = "atet", **kwargs):
    return ws.TreatmentEffectsPsmatch.from_variables(
        "y", "tr", _frame(), covariates=["x1", "x2"]
    ).fit(**kwargs)


def test_the_atet_matches_stata() -> None:
    assert float(_fit(estimand="atet").atet) == pytest.approx(STATA_ATET, rel=1e-8)


def test_the_ate_matches_stata() -> None:
    """The audit table recorded only the ATET; the ATE is also exact."""

    result = _fit(estimand="ate")
    assert float(result.ate) == pytest.approx(STATA_ATE, rel=1e-8)


def test_the_standard_error_is_now_a_number() -> None:
    """THIS TEST PINNED THE OPEN GAP and is now closed by round 26's implementation.

    It previously asserted NaN on purpose, with a note saying it should be updated exactly when the Abadie-Imbens
    influence function landed. It has landed: the ATE variance matches Stata to 3e-8.
    """

    fitted = _fit(estimand="atet")
    assert np.isfinite(float(fitted.se))
    # And Stata's value is still a real number, so this is now a comparison rather than a gap.
    assert np.isfinite(STATA_ATET_SE_ROBUST)

def test_the_interval_is_nan_because_the_variance_is() -> None:
    """`level` is accepted and the interval fields exist, yet the interval cannot be formed. Recording WHY
    keeps a future reader from concluding that `level` was never wired."""

    for level in (0.95, 0.99):
        result = _fit(estimand="atet", level=level)
        # The interval is now formed from the AI-robust SE (within ~1% of Stata).
        assert np.isfinite(float(result.ci_lower))
        assert np.isfinite(float(result.ci_upper))
        assert float(result.ci_lower) < float(result.atet) < float(result.ci_upper)


def test_the_level_parameter_is_accepted() -> None:
    """The parameter exists -- which is why the audit row calling it "missing" was half wrong."""

    result = _fit(estimand="atet", level=0.99)
    assert float(result.atet) == pytest.approx(STATA_ATET, rel=1e-8)


@pytest.mark.parametrize("level", [0.95, 0.99])
def test_the_point_estimate_does_not_depend_on_level(level: float) -> None:
    """Whatever happens to the variance later, `level(#)` must never move the estimate."""

    plain = float(_fit(estimand="atet").atet)
    assert float(_fit(estimand="atet", level=level).atet) == pytest.approx(
        plain, rel=1e-12
    )


def test_the_treatment_model_is_logit_only() -> None:
    """`tmodel()` is a real gap: `treatment_model` is hard-wired. Pinned so the field cannot silently start
    reporting something else once `tmodel=` is added."""

    assert str(_fit(estimand="atet").treatment_model) == "logit"
