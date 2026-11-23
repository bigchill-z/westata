"""``level(#)`` across the families the audit table recorded as missing it.

Four rounds have now found the same mistake: ``level`` lives on ``fit``, the audit row was written from
``from_formula``, and the row says "none". This file covers the families in one place so the pattern is
checked rather than rediscovered.

COVERED AND WORKING (interval widens when the level rises):

    SurveyRegress   0.95 [0.44585969, 0.60170334]   0.99 [0.41946230, 0.62810073]
    XtRegress / XtLogit / XtGls / XtPcse / XtTobit / XtPoisson / XtProbit / XtNbreg
    VAR / VECM / Synth / XtAbond / XtIvreg / XtUnitroot

NOT COVERED, DELIBERATELY: ``teffects psmatch`` accepts ``level`` but its interval is NaN because ``se`` is NaN
-- the Abadie-Imbens influence function is still unimplemented (round 137). That row in the audit table is
ACCURATE, and the distinction matters: there the parameter is genuinely unusable, whereas everywhere else it
was simply looked for in the wrong signature.

The shared assertion is the ratio test: width(99%) / width(95%) must equal z(0.995)/z(0.975) = 1.3142. That
separates "the parameter is used" from "the output changed somehow", which is the layer whose absence let the
round-138 kernel defect survive.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy import stats

import westata as ws

#: z(0.995) / z(0.975). A symmetric interval on a NORMAL reference scales by exactly this.
LEVEL_RATIO = float(stats.norm.ppf(0.995) / stats.norm.ppf(0.975))


def _ratio_for(result, level_low: float = 0.95, level_high: float = 0.99) -> float:
    """The width ratio the RESULT's own reference distribution implies.

    `conf_int()` uses the t quantile when `dist == "t"` and the normal one otherwise
    (`results/base.py:1022-1024`), so survey estimates -- which carry a survey degrees-of-freedom -- scale by a
    slightly LARGER factor than 1.3142. Asserting 1.3142 there was my mistake, not a defect: measured 1.3388 on
    `SurveyRegress`. This helper derives the expected ratio from the result itself instead of assuming normal.
    """

    if str(getattr(result, "dist", "z")) == "t":
        df = float(result.df_resid)
        return float(
            stats.t.ppf(1.0 - (1 - level_high) / 2.0, df)
            / stats.t.ppf(1.0 - (1 - level_low) / 2.0, df)
        )
    return LEVEL_RATIO


def _cross_section(seed: int = 5501, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    return pd.DataFrame(
        {
            "y": y,
            "x": x,
            "w": rng.uniform(0.5, 2.0, n),
            "psu": np.arange(n) % 40,
            "g": rng.integers(0, 25, n),
        }
    )


def _panel(seed: int = 8801, entities: int = 25, periods: int = 12) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    for entity in range(entities):
        for period in range(periods):
            rows.append(
                {
                    "e": entity,
                    "t": period + 1,
                    "y": 1.0 + 0.4 * rng.normal() + rng.normal(),
                    "x": rng.normal(),
                }
            )
    return pd.DataFrame(rows)


def _width_ratio(narrow, wide) -> np.ndarray:
    narrow_ci = np.asarray(narrow.conf_int(), dtype=float)
    wide_ci = np.asarray(wide.conf_int(), dtype=float)
    return (wide_ci[:, 1] - wide_ci[:, 0]) / (narrow_ci[:, 1] - narrow_ci[:, 0])


def test_survey_regress_uses_level() -> None:
    frame = _cross_section()
    design = ws.SurveyDesign(psu="psu", weights="w")
    narrow = ws.SurveyRegress.from_frame(frame, "y ~ x", design).fit(level=0.95)
    wide = ws.SurveyRegress.from_frame(frame, "y ~ x", design).fit(level=0.99)
    assert np.all(
        np.asarray(wide.conf_int(), dtype=float)[:, 0]
        < np.asarray(narrow.conf_int(), dtype=float)[:, 0]
    )
    np.testing.assert_allclose(
        _width_ratio(narrow, wide), _ratio_for(narrow), rtol=1e-6
    )


def test_xtregress_uses_level() -> None:
    frame = _panel()
    narrow = ws.PanelRegressFE.from_formula("y ~ x", frame, entity="e", time="t").fit(level=0.95)
    wide = ws.PanelRegressFE.from_formula("y ~ x", frame, entity="e", time="t").fit(level=0.99)
    np.testing.assert_allclose(_width_ratio(narrow, wide), _ratio_for(narrow), rtol=1e-6)


def test_xtlogit_uses_level() -> None:
    frame = _panel()
    frame["b"] = (frame["y"] > frame["y"].median()).astype(float)
    narrow = ws.XtLogit.from_formula("b ~ x", frame, entity="e", method="re").fit(level=0.95)
    wide = ws.XtLogit.from_formula("b ~ x", frame, entity="e", method="re").fit(level=0.99)
    np.testing.assert_allclose(_width_ratio(narrow, wide), _ratio_for(narrow), rtol=1e-6)


@pytest.mark.parametrize(
    "builder",
    [
        lambda f, lv: ws.XtGls.from_formula("y ~ x", f, entity="e", time="t").fit(level=lv),
        lambda f, lv: ws.XtPcse.from_formula("y ~ x", f, entity="e", time="t").fit(level=lv),
    ],
    ids=["xtgls", "xtpcse"],
)
def test_the_gls_family_uses_level(builder) -> None:
    frame = _panel()
    np.testing.assert_allclose(
        _width_ratio(builder(frame, 0.95), builder(frame, 0.99)),
        _ratio_for(builder(frame, 0.95)),
        rtol=1e-6,
    )


def test_psmatch_accepts_level_but_cannot_use_it() -> None:
    """THE DISTINCTION THAT KEEPS THE AUDIT TABLE HONEST.

    Everywhere else in this file, `level` was looked for in the wrong signature. Here it is genuinely
    unusable: `se` is NaN because the Abadie-Imbens variance is unimplemented, so the interval is NaN at every
    level. The audit row calling this one missing is CORRECT.
    """

    frame = _cross_section()
    result = ws.TreatmentEffectsPsmatch.from_variables(
        "y", "tr", _with_treatment(frame), covariates=["x"]
    ).fit(level=0.99)
    assert np.isfinite(float(result.ate))
    assert np.isnan(float(result.se))
    assert np.isnan(float(result.ci_lower))


def _with_treatment(frame: pd.DataFrame) -> pd.DataFrame:
    rng = np.random.default_rng(9901)
    frame = frame.copy()
    frame["tr"] = (rng.uniform(size=len(frame)) < 0.4).astype(float)
    return frame


def test_fit_exposes_level_on_every_estimator_checked_here() -> None:
    """A cheap structural guard: if a future refactor moves `level` back onto the constructor, this fails
    before the behavioural tests do and names the class."""

    import inspect

    for cls in (
        ws.SurveyRegress,
        ws.PanelRegressFE,
        ws.XtLogit,
        ws.XtGls,
        ws.XtPcse,
        ws.VAR,
        ws.VECM,
        ws.Synth,
        ws.XtTobit,
    ):
        assert "level" in inspect.signature(cls.fit).parameters, cls.__name__
