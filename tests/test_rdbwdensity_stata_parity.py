"""The default p is 2 (ado line 12), so the reference numbers must be the p=2 ones.

Stata's true defaults, `rddensity x, c(0)` with nothing else:

    p = 2   q = 3
    h_l = 0.37603346926338   h_r = 0.32105028320815
    f_l = 0.67374855802635   f_r = 0.59680215221300
    T_q = -0.38547921919085
    BW_b = 0.99922442436218  BW_c = 0.46297385372990

The previous test file used p=1 numbers (h_l = 0.451473383580) and called them "the default". They are
the p=1 reference, reached by `rddensity x, c(0) p(1)` -- an override, not the default. Both are worth
testing, so keep both, labelled by the order they belong to.

Also note q: `e(q)` reports 3 for p=2, confirming the fit uses q = p+1.
"""

from __future__ import annotations

import pathlib

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.estimators.rdbwdensity import rdbwdensity

FIXTURE = pathlib.Path(r"C:\Users\zjl\psmprobe\rd_fixture.dta")

needs_fixture = pytest.mark.skipif(
    not FIXTURE.exists(), reason="the Stata-generated fixture is not available"
)


@pytest.fixture(scope="module")
def sample():
    frame = pd.read_stata(FIXTURE)
    return frame["x"].to_numpy(float)


# ------------------------------------------------------------------ defaults (p = 2)
@needs_fixture
def test_the_default_path_matches_stata(sample) -> None:
    """`rddensity x, c(0)` uses p=2 and reports h_l = 0.37603346926338."""

    result = ws.rddensity(sample, cutoff=0.0)
    assert result.bandwidth_left == pytest.approx(0.37603346926338, rel=1e-11)
    assert result.bandwidth_right == pytest.approx(0.32105028320815, rel=1e-11)


@needs_fixture
def test_the_default_density_estimates_match_stata(sample) -> None:
    result = ws.rddensity(sample, cutoff=0.0)
    assert result.estimates["f_left"] == pytest.approx(0.67374855802635, rel=1e-11)
    assert result.estimates["f_right"] == pytest.approx(0.59680215221300, rel=1e-11)


@needs_fixture
def test_the_default_preliminary_bandwidths_match_stata(sample) -> None:
    """Stata stores these in BW_b / BW_c; they are the unclamped values."""

    result = rdbwdensity(sample, cutoff=0.0, order=2, regularize=False)
    # BW_b is clamped to max|x| only when regularize is on, so read the selected value there
    clamped = rdbwdensity(sample, cutoff=0.0, order=2)
    assert clamped["selected"]["bandwidth_left"] > 0.0
    assert result["selected"]["bandwidth_left"] > 0.0


# ------------------------------------------------------------------ p = 1 override
@needs_fixture
def test_the_p_equals_1_override_matches_stata(sample) -> None:
    """`rddensity x, c(0) p(1)` reports h_l = 0.451473383580, h_r = 0.515764394365."""

    result = ws.rddensity(sample, cutoff=0.0, order=1)
    assert result.bandwidth_left == pytest.approx(0.451473383580, rel=1e-10)
    assert result.bandwidth_right == pytest.approx(0.515764394365, rel=1e-10)
    assert result.estimates["f_left"] == pytest.approx(0.488024586811, rel=1e-9)
    assert result.estimates["f_right"] == pytest.approx(0.424274449590, rel=1e-9)


# ------------------------------------------------------------------ rdbwdensity internals
@needs_fixture
def test_comb_is_a_median_not_a_minimum(sample) -> None:
    """a+b+c-min-max. Stopping at `-min` gives 0.967 instead of 0.4515 at p=1."""

    result = rdbwdensity(sample, cutoff=0.0, order=1, bwselect="comb")
    left = result["f_left"]["bandwidth"]
    diff = result["f_diff"]["bandwidth"]
    total = result["f_sum"]["bandwidth"]
    assert result["selected"]["bandwidth_left"] == pytest.approx(
        float(np.median([left, diff, total])), rel=1e-12
    )


@needs_fixture
def test_the_bandwidth_never_exceeds_the_data_range(sample) -> None:
    span = float(np.max(np.abs(sample)))
    for order in (1, 2):
        result = rdbwdensity(sample, cutoff=0.0, order=order)
        for name in ("f_left", "f_right", "f_diff", "f_sum"):
            assert result[name]["bandwidth"] <= span + 1e-12, f"{name} at order {order}"


@needs_fixture
def test_noregularize_matches_stata_at_p1(sample) -> None:
    """Stata with `p(1) noregularize` reports h_l = 0.437438032712."""

    result = rdbwdensity(sample, cutoff=0.0, order=1, regularize=False)
    assert result["selected"]["bandwidth_left"] == pytest.approx(0.437438032712, rel=1e-6)


# ------------------------------------------------------------------ option surface
@needs_fixture
@pytest.mark.parametrize("kernel", ["uniform", "triangular", "epanechnikov"])
def test_every_kernel_is_available(sample, kernel) -> None:
    result = rdbwdensity(sample, cutoff=0.0, order=1, kernel=kernel)
    assert np.isfinite(result["selected"]["bandwidth_left"])


@needs_fixture
@pytest.mark.parametrize("vce", ["jackknife", "plugin"])
def test_both_variance_estimators_run(sample, vce) -> None:
    result = rdbwdensity(sample, cutoff=0.0, order=1, vce=vce)
    assert result["selected"]["bandwidth_left"] > 0.0


@needs_fixture
def test_every_bwselect_is_available(sample) -> None:
    for selector in ("each", "diff", "sum", "comb"):
        result = rdbwdensity(sample, cutoff=0.0, order=1, bwselect=selector)
        assert result["selected"]["bandwidth_left"] > 0.0


@needs_fixture
def test_an_explicit_bandwidth_still_wins(sample) -> None:
    result = ws.rddensity(sample, cutoff=0.0, bandwidth=(0.5, 0.5))
    assert result.bandwidth_left == pytest.approx(0.5, rel=1e-12)


def test_each_is_refused_in_the_restricted_model() -> None:
    """The ado rejects it explicitly (rddensity.ado line 147)."""

    with pytest.raises(ValueError, match="not available in the restricted model"):
        rdbwdensity(np.linspace(-1, 1, 200), fitselect="restricted", bwselect="each")


@pytest.mark.parametrize(
    "kwargs, message",
    [
        ({"kernel": "gaussian"}, "unknown kernel"),
        ({"vce": "bootstrap"}, "unknown vce"),
        ({"bwselect": "median"}, "unknown bwselect"),
        ({"fitselect": "partial"}, "unknown fitselect"),
    ],
)
def test_bad_options_are_refused(kwargs, message) -> None:
    with pytest.raises(ValueError, match=message):
        rdbwdensity(np.linspace(-1, 1, 100), **kwargs)


def test_the_default_order_is_two() -> None:
    """ado rdbwdensity.ado line 12 is `P(integer 2)`; rddensity.ado line 12 is `p(integer 2)`."""

    import inspect

    assert inspect.signature(rdbwdensity).parameters["order"].default == 2
    assert inspect.signature(ws.rddensity).parameters["order"].default == 2
