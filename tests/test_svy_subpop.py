"""``svy, subpop()``: estimate on a subpopulation while keeping the full design.

Audit 8.14 recorded this as the last gap in the survey row.

THE WHOLE POINT IS THAT IT IS NOT AN `if` FILTER. MEASURED on StataNow 19.5 (400 rows, 20 PSUs, 4 strata, with 7 PSUs
entirely outside the subpopulation):

    svy, subpop(sub): mean y      b 1.2631135   se .08330362
    svy: mean y if sub==1         b 1.2631135   se .08545246

IDENTICAL point estimates, DIFFERENT standard errors. The `if` form removes the excluded PSUs from the design, so each
stratum contributes fewer PSUs; `subpop` keeps every PSU in the design and lets the excluded ones contribute zero, so
the stratum still counts as sampled. That is why an implementation that simply filters rows reproduces the estimate and
misses the standard error.

ON A FIXTURE WHERE EVERY PSU RETAINS SOME SELECTED OBSERVATIONS the two coincide -- that was my first measurement and
it made the options look equivalent. The distinguishing fixture needs PSUs that fall entirely outside the
subpopulation, and one is built below.

IMPLEMENTATION: the out-of-subpopulation rows keep their place (so PSU numbering survives) and their weights become
zero. The strict-positivity check on declared weights is relaxed for the internal column only.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame(seed: int = 4401, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    psu = np.repeat(np.arange(20), 20)
    strata = np.repeat(np.arange(4), 100)
    weight = rng.uniform(0.5, 2.0, n)
    y = 1.0 + 0.5 * (psu % 2) + rng.normal(size=n)
    # Every third PSU falls ENTIRELY outside the subpopulation, which is what separates subpop from an if filter.
    sub = np.repeat((np.arange(20) % 3 != 0).astype(float), 20)
    return pd.DataFrame(
        {
            "psu": psu + 1,
            "strata": strata + 1,
            "w": weight,
            "y": y,
            "sub": sub,
        }
    )


def _fit(**design_kwargs):
    frame = _frame()
    design = ws.SurveyDesign.from_frame(
        frame, psu="psu", strata="strata", weights="w", **design_kwargs
    )
    return ws.SurveyMean.from_frame("y", frame, design=design).fit()


def test_subpop_is_accepted() -> None:
    """THE FEATURE: the design had no such field."""

    assert _fit(subpop="sub") is not None


def test_the_estimate_matches_stata() -> None:
    """MEASURED: 1.2631135."""

    assert float(np.asarray(_fit(subpop="sub").params, dtype=float)[0]) == pytest.approx(
        1.2631135, abs=1e-7
    )


def test_the_standard_error_matches_stata() -> None:
    """MEASURED: .08330362. This is the number an `if` filter gets WRONG (.08545246)."""

    assert float(np.asarray(_fit(subpop="sub").bse, dtype=float)[0]) == pytest.approx(
        0.08330362, abs=1e-8
    )


def test_it_is_not_the_same_as_filtering_the_frame() -> None:
    """THE DISTINGUISHING ASSERTION. Same estimate, different standard error -- so an implementation that merely
    drops rows outside the subpopulation fails here."""

    subpopulation = _fit(subpop="sub")
    filtered = _fit()
    frame = _frame()
    frame = frame[frame["sub"] != 0].reset_index(drop=True)
    design = ws.SurveyDesign.from_frame(
        frame, psu="psu", strata="strata", weights="w"
    )
    filtered = ws.SurveyMean.from_frame("y", frame, design=design).fit()

    assert float(np.asarray(subpopulation.params, dtype=float)[0]) == pytest.approx(
        float(np.asarray(filtered.params, dtype=float)[0]), abs=1e-10
    )
    assert float(np.asarray(subpopulation.bse, dtype=float)[0]) != pytest.approx(
        float(np.asarray(filtered.bse, dtype=float)[0]), abs=1e-6
    )


def test_the_plain_design_is_unaffected() -> None:
    """No subpop means the ordinary path, unchanged."""

    assert float(np.asarray(_fit().params, dtype=float)[0]) == pytest.approx(
        1.2937385, abs=1e-7
    )


def test_the_subpopulation_estimate_differs_from_the_full_sample() -> None:
    """A field that were accepted and ignored would leave the two equal."""

    full = float(np.asarray(_fit().params, dtype=float)[0])
    sub = float(np.asarray(_fit(subpop="sub").params, dtype=float)[0])
    assert abs(full - sub) > 1e-3


def test_every_observation_selected_reproduces_the_full_sample() -> None:
    """A subpop of ones selects everything, so the answer must be the plain one."""

    frame = _frame()
    frame["all"] = 1.0
    design = ws.SurveyDesign.from_frame(
        frame, psu="psu", strata="strata", weights="w", subpop="all"
    )
    fitted = ws.SurveyMean.from_frame("y", frame, design=design).fit()
    assert float(np.asarray(fitted.params, dtype=float)[0]) == pytest.approx(
        1.2937385, abs=1e-7
    )


def test_an_empty_subpopulation_is_refused() -> None:
    frame = _frame()
    frame["none"] = 0.0
    design = ws.SurveyDesign.from_frame(
        frame, psu="psu", strata="strata", weights="w", subpop="none"
    )
    with pytest.raises(Exception, match="subpopulation|selects no"):
        ws.SurveyMean.from_frame("y", frame, design=design).fit()


def test_a_missing_subpop_column_names_the_problem() -> None:
    frame = _frame()
    design = ws.SurveyDesign.from_frame(
        frame, psu="psu", strata="strata", weights="w", subpop="nope"
    )
    with pytest.raises(Exception, match="subpopulation"):
        ws.SurveyMean.from_frame("y", frame, design=design).fit()
