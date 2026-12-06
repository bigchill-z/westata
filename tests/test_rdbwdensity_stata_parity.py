"""rddensity/rdbwdensity now reproduce Stata's DEFAULTS. The old tests asserted the wrong reference.

The previous test file asserted `h_l == 0.9992244244`, which is `max|x|` on the fixture -- the upper
clamp binding, not a real bandwidth. That value came from a `restricted`/`plugin` run, while
`rddensity`'s defaults are `fitselect(unrestricted)` and `vce(jackknife)` and `bwselect(comb)`.

The true reference, measured this session with `rddensity x, c(0) p(1)`:

    h_l = 0.451473383580    h_r = 0.515764394365
    f_l = 0.488024586811    f_r = 0.424274449590
    T_q = -0.590669465131

and with the option overrides:

    nomasspoints    h_l = 0.451473383580   T_q = -0.590669465131   (no effect on this fixture)
    noregularize    h_l = 0.437438032712   T_q = -0.199110620030
    nlocalmin(50)   h_l = 0.451473383580   T_q = -0.590669465131   (no effect here)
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


@needs_fixture
def test_the_selected_bandwidth_matches_stata(sample) -> None:
    """`rddensity x, c(0) p(1)` reports h_l = 0.451473383580, h_r = 0.515764394365."""

    result = rdbwdensity(sample, cutoff=0.0, order=1)
    assert result["selected"]["bandwidth_left"] == pytest.approx(0.451473383580, rel=1e-10)
    assert result["selected"]["bandwidth_right"] == pytest.approx(0.515764394365, rel=1e-10)


@needs_fixture
def test_the_diff_and_sum_targets_match_stata(sample) -> None:
    """out[3] and out[4] are exact; `comb` takes their median with out[1]/out[2]."""

    result = rdbwdensity(sample, cutoff=0.0, order=1)
    assert result["f_diff"]["bandwidth"] == pytest.approx(0.515764394365, rel=1e-10)
    assert result["f_sum"]["bandwidth"] == pytest.approx(0.451473383580, rel=1e-10)


@needs_fixture
def test_comb_is_a_median_not_a_minimum(sample) -> None:
    """a+b+c-min-max. Stopping at `-min` turns the median into something else and gives 0.967."""

    result = rdbwdensity(sample, cutoff=0.0, order=1, bwselect="comb")
    left = result["f_left"]["bandwidth"]
    diff = result["f_diff"]["bandwidth"]
    total = result["f_sum"]["bandwidth"]
    expected = float(np.median([left, diff, total]))
    assert result["selected"]["bandwidth_left"] == pytest.approx(expected, rel=1e-12)


@needs_fixture
def test_the_noregularize_variant_matches_stata(sample) -> None:
    """Stata with noregularize reports h_l = 0.437438032712."""

    result = rdbwdensity(sample, cutoff=0.0, order=1, regularize=False)
    assert result["selected"]["bandwidth_left"] == pytest.approx(0.437438032712, rel=1e-6)


@needs_fixture
def test_the_bandwidth_never_exceeds_the_data_range(sample) -> None:
    span = float(np.max(np.abs(sample)))
    for order in (1, 2):
        result = rdbwdensity(sample, cutoff=0.0, order=order)
        for name in ("f_left", "f_right", "f_diff", "f_sum"):
            assert result[name]["bandwidth"] <= span + 1e-12, f"{name} at order {order}"


@needs_fixture
def test_rddensity_defaults_match_stata_end_to_end(sample) -> None:
    """The whole point: the DEFAULT path, no explicit bandwidth, must land on Stata's numbers."""

    result = ws.rddensity(sample, cutoff=0.0)
    assert result.bandwidth_left == pytest.approx(0.451473383580, rel=1e-10)
    assert result.bandwidth_right == pytest.approx(0.515764394365, rel=1e-10)
    assert result.estimates["f_left"] == pytest.approx(0.488024586811, rel=1e-9)
    assert result.estimates["f_right"] == pytest.approx(0.424274449590, rel=1e-9)


@needs_fixture
def test_an_explicit_bandwidth_still_wins(sample) -> None:
    result = ws.rddensity(sample, cutoff=0.0, bandwidth=(0.5, 0.5))
    assert result.bandwidth_left == pytest.approx(0.5, rel=1e-12)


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


def test_each_is_refused_in_the_restricted_model() -> None:
    """The ado rejects it explicitly (rddensity.ado line 147)."""

    with pytest.raises(ValueError, match="not available in the restricted model"):
        rdbwdensity(
            np.linspace(-1, 1, 200),
            fitselect="restricted",
            bwselect="each",
        )


def test_an_unknown_kernel_is_refused() -> None:
    with pytest.raises(ValueError, match="unknown kernel"):
        rdbwdensity(np.linspace(-1, 1, 100), kernel="gaussian")


def test_an_unknown_vce_is_refused() -> None:
    with pytest.raises(ValueError, match="unknown vce"):
        rdbwdensity(np.linspace(-1, 1, 100), vce="bootstrap")


def test_an_unknown_bwselect_is_refused() -> None:
    with pytest.raises(ValueError, match="unknown bwselect"):
        rdbwdensity(np.linspace(-1, 1, 100), bwselect="median")
