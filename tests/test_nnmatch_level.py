"""``teffects nnmatch ..., level(#)`` actually changes the confidence interval.

``level`` IS AN INTERVAL ONLY in Stata: ``b`` and ``se`` are identical across levels and only the
critical value moves. MEASURED on StataNow 19.5 (400 rows): the point estimate and standard error were
0.1143205264 in both ``teffects nnmatch (y x1 x2) (tr)`` and the same call with ``level(90)``.

THE DEFECT THIS TEST EXISTS FOR: ``fit(level=...)`` was accepted and ignored. The class-level wrapper in
``_level.py`` stamps ``_level`` onto the RESULT, which happens after the interval has already been
computed, and the interval builder had ``norm.ppf(0.975)`` hard-coded. Measured before the fix:

    level=0.95  width 0.46783853
    level=0.90  width 0.46783853    identical -- the parameter did nothing

That is the worst shape for a silent bug: a plausible interval comes out either way, so nothing looks
wrong unless the widths are compared against ``2 * z * se``.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy.stats import norm

import westata as ws

#: StataNow 19.5, unchanged by `level`.
STATA_ATE = 1.9034052184


def _frame(seed: int = 3311) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 400
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    probability = 1.0 / (1.0 + np.exp(-(-0.2 + 0.8 * x1 + 0.3 * x2)))
    treated = (rng.uniform(size=n) < probability).astype(float)
    y = 1.0 + 2.0 * treated + 0.5 * x1 + 0.3 * x2 + rng.normal(size=n)
    return pd.DataFrame({"y": y, "tr": treated, "x1": x1, "x2": x2})


@pytest.fixture(scope="module")
def model():
    frame = _frame()
    return ws.NearestNeighbourMatching.from_variables(
        "y", "tr", frame, covariates=["x1", "x2"]
    )


def test_the_point_estimate_matches_stata(model) -> None:
    assert float(model.fit().estimate) == pytest.approx(STATA_ATE, rel=1e-9)


@pytest.mark.parametrize("level", [0.90, 0.95, 0.99])
def test_the_interval_width_follows_the_level(model, level: float) -> None:
    """THE CENTRAL ASSERTION: width must be ``2 * z(level) * se``, not a fixed 95%."""

    result = model.fit(level=level)
    width = float(result.ci_upper) - float(result.ci_lower)
    expected = 2.0 * float(norm.ppf(0.5 + level / 2.0)) * float(result.std_err)
    assert width == pytest.approx(expected, rel=1e-12)


def test_a_narrower_level_gives_a_narrower_interval(model) -> None:
    """A guard that would have caught the original defect: the widths must differ."""

    wide = model.fit(level=0.99)
    narrow = model.fit(level=0.90)
    wide_width = float(wide.ci_upper) - float(wide.ci_lower)
    narrow_width = float(narrow.ci_upper) - float(narrow.ci_lower)
    assert wide_width > narrow_width
    assert abs(wide_width - narrow_width) > 1e-3


def test_the_level_leaves_the_estimate_and_standard_error_alone(model) -> None:
    """Stata's `level(#)` is an interval option only -- it must not move any estimate."""

    default = model.fit()
    ninety = model.fit(level=0.90)
    assert float(ninety.estimate) == pytest.approx(float(default.estimate), rel=1e-14)
    assert float(ninety.std_err) == pytest.approx(float(default.std_err), rel=1e-14)


def test_the_default_is_still_ninety_five(model) -> None:
    """`fit()` with no argument must equal `fit(level=0.95)`, so the default did not drift."""

    default = model.fit()
    explicit = model.fit(level=0.95)
    assert float(default.ci_lower) == pytest.approx(float(explicit.ci_lower), rel=1e-14)
    assert float(default.ci_upper) == pytest.approx(float(explicit.ci_upper), rel=1e-14)
