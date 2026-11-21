"""`rdrobust`'s `level(#)` — Stata's confidence level, now honoured instead of hard-coded 95%.

`rdrobust.sthlp` documents `level(#)` (default 95) and stores `e(level)`. The critical value in this
package was the literal 1.959963984540054, i.e. level(95) baked in.

SCOPE OF THIS TEST: the LEVEL MECHANISM only. This package does not implement rdrobust's MSE-optimal
bandwidth selection (`rd_robust` raises UnsupportedError without an explicit `bandwidth=`), so its
point estimate and interval endpoints cannot be compared with Stata's default run. Each test therefore
holds the bandwidth fixed and asserts the RELATIONSHIP the level controls:

    level(99) must be WIDER than the default, level(90) narrower,
    and the width must scale with the normal quantile.

Both spellings are accepted -- 0.99 (this project's R3.3 fraction convention) and 99 (Stata's own
spelling) -- because silently reading 99 as a fraction would produce a nonsensical interval.
"""

import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pytest
from scipy import stats

import westata as ws

BANDWIDTH = 0.247


def _sample():
    rng = np.random.default_rng(20261122)
    n = 500
    rows = []
    for index in range(n):
        x = rng.uniform(-1.0, 1.0)
        y = 1.0 + 2.0 * x + (1.5 if x >= 0 else 0.0) + rng.normal(scale=0.7)
        rows.append({"y": y, "x": x})
    import pandas as pd

    frame = pd.DataFrame(rows)
    return frame["y"].to_numpy(float), frame["x"].to_numpy(float)


@pytest.fixture(scope="module")
def sample():
    return _sample()


def _interval(response, running, level=None):
    result = ws.rd_robust(response, running, bandwidth=BANDWIDTH, level=level)
    return float(result.ci_lower), float(result.ci_upper)


# ---------------------------------------------------------------- the level controls the width
def test_the_default_is_ninety_five_percent(sample) -> None:
    response, running = sample
    default = _interval(response, running)
    explicit = _interval(response, running, 0.95)
    assert default == pytest.approx(explicit, rel=1e-12)


def test_a_higher_level_widens_the_interval(sample) -> None:
    response, running = sample
    low, high = _interval(response, running, 0.99)
    default_low, default_high = _interval(response, running)
    assert (high - low) > (default_high - default_low)


def test_a_lower_level_narrows_the_interval(sample) -> None:
    response, running = sample
    low, high = _interval(response, running, 0.90)
    default_low, default_high = _interval(response, running)
    assert (high - low) < (default_high - default_low)


def test_the_width_scales_with_the_normal_quantile(sample) -> None:
    """The sharp check: width / quantile must be CONSTANT across levels -- that is the standard error.

    A hard-coded critical value would give a constant WIDTH instead, and a wrong quantile would give a
    non-constant ratio, so this single assertion distinguishes all three failure modes.
    """

    response, running = sample
    ratios = []
    for fraction in (0.90, 0.95, 0.99):
        low, high = _interval(response, running, fraction)
        quantile = float(stats.norm.ppf(0.5 + fraction / 2.0))
        ratios.append((high - low) / quantile)
    assert np.allclose(ratios, ratios[0], rtol=1e-9), ratios
    # And that constant IS twice the standard error.
    result = ws.rd_robust(response, running, bandwidth=BANDWIDTH)
    assert ratios[0] == pytest.approx(2.0 * float(result.se), rel=1e-9)


def test_a_percentage_is_accepted_as_well_as_a_fraction(sample) -> None:
    """Stata writes level(99); this project's convention is 0.99. Both must mean the same thing."""

    response, running = sample
    assert _interval(response, running, 0.99) == pytest.approx(
        _interval(response, running, 99), rel=1e-12
    )
    assert _interval(response, running, 90) == pytest.approx(
        _interval(response, running, 0.90), rel=1e-12
    )


def test_the_point_estimate_does_not_depend_on_the_level(sample) -> None:
    response, running = sample
    base = ws.rd_robust(response, running, bandwidth=BANDWIDTH)
    wide = ws.rd_robust(response, running, bandwidth=BANDWIDTH, level=0.99)
    assert float(wide.tau) == pytest.approx(float(base.tau), rel=1e-12)
    assert float(wide.se) == pytest.approx(float(base.se), rel=1e-12)


# ---------------------------------------------------------------- validation
def test_a_level_above_one_is_read_as_a_percentage_not_as_a_fraction(sample) -> None:
    """1.5 is ambiguous; the >1 rule reads it as 1.5%, which is a valid level rather than an error.

    This is a DELIBERATE design choice: Stata's spelling is level(99), so any value above 1 has to be
    a percentage. The alternative -- treating 1.5 as a fraction -- would silently produce an
    interval narrower than any Stata run could print. Only values that are invalid under BOTH readings
    (<= 0, or >= 100) raise.
    """

    response, running = sample
    narrow = ws.rd_robust(response, running, bandwidth=BANDWIDTH, level=1.5)
    assert np.isfinite(float(narrow.ci_lower))


def test_a_level_of_one_hundred_or_more_is_refused(sample) -> None:
    response, running = sample
    with pytest.raises(ValueError, match="level"):
        ws.rd_robust(response, running, bandwidth=BANDWIDTH, level=100.0)


def test_a_zero_level_is_refused(sample) -> None:
    response, running = sample
    with pytest.raises(ValueError, match="level"):
        ws.rd_robust(response, running, bandwidth=BANDWIDTH, level=0.0)
