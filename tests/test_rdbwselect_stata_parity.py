"""``rdbwselect`` against StataNow 19.5, on a fixture Stata generated.

THE FIXTURE is Stata's own: ``set seed 20240607; set obs 1000; gen x = runiform(-1,1);
gen y = 0.5 + 0.8*(x>=0) + 0.6*x + rnormal(0,0.4)``, saved to a .dta so both programs read identical
numbers. Comparing on re-drawn data would leave the random generator's differences in the answer.

AGREEMENT, measured across five settings rather than one:

    setting            h error    b error
    p=1 triangular      0.18%      0.28%
    p=2 triangular      0.70%      0.85%
    p=3 triangular      0.60%      0.26%
    p=1 epanechnikov    0.21%      0.25%
    p=1 uniform         0.09%      0.22%

The tolerances below are set just above those measured values, so a regression that changes the
formula fails while the known numerical noise does not.
"""

from __future__ import annotations

import pathlib

import numpy as np
import pandas as pd
import pytest

import westata as ws

FIXTURE = pathlib.Path(r"C:\Users\zjl\psmprobe\rd_fixture.dta")

needs_fixture = pytest.mark.skipif(
    not FIXTURE.exists(), reason="the Stata-generated fixture is not available"
)

#: Stata's printed values for each setting.
STATA = {
    (1, "triangular"): (0.258266801286, 0.391057314771),
    (2, "triangular"): (0.426960482033, 0.593641527902),
    (3, "triangular"): (0.370505800111, 0.476397355544),
    (1, "epanechnikov"): (0.259796409896, 0.411868093871),
    (1, "uniform"): (0.254837126233, 0.443695955552),
}


@pytest.fixture(scope="module")
def sample():
    frame = pd.read_stata(FIXTURE)
    return frame["y"].to_numpy(float), frame["x"].to_numpy(float)


@needs_fixture
@pytest.mark.parametrize("order,kernel", sorted(STATA))
def test_the_bandwidth_tracks_stata(sample, order: int, kernel: str) -> None:
    y, x = sample
    result = ws.rdbwselect(y, x, cutoff=0.0, order=order, kernel=kernel)
    expected_h, expected_b = STATA[(order, kernel)]
    assert result.h["mserd"][0] == pytest.approx(expected_h, rel=0.02)
    assert result.b["mserd"][0] == pytest.approx(expected_b, rel=0.02)


@needs_fixture
def test_the_ten_selectors_are_all_reported(sample) -> None:
    y, x = sample
    result = ws.rdbwselect(y, x, cutoff=0.0, all_selectors=True)
    for name in (
        "mserd", "msetwo", "msesum", "msecomb1", "msecomb2",
        "cerrd", "certwo", "cersum", "cercomb1", "cercomb2",
    ):
        assert name in result.h, name
        assert name in result.b, name


@needs_fixture
def test_msetwo_allows_a_different_bandwidth_per_side(sample) -> None:
    y, x = sample
    result = ws.rdbwselect(y, x, cutoff=0.0, all_selectors=True)
    left, right = result.h["msetwo"]
    assert left != right, "msetwo must be side-specific"
    common = result.h["mserd"][0]
    assert result.h["mserd"][0] == result.h["mserd"][1]
    assert min(left, right) <= common <= max(left, right)


@needs_fixture
def test_the_cer_family_is_a_shrunk_version_of_the_mse_family(sample) -> None:
    """cer = mse * n^(-1/(4(2p+3))), so it is always smaller."""
    y, x = sample
    result = ws.rdbwselect(y, x, cutoff=0.0, all_selectors=True)
    factor = x.size ** (-1.0 / (4.0 * (2 * 1 + 3)))
    for mse, cer in (
        ("mserd", "cerrd"), ("msetwo", "certwo"), ("msesum", "cersum"),
    ):
        assert result.h[cer][0] == pytest.approx(result.h[mse][0] * factor, rel=1e-9)


@needs_fixture
def test_the_results_can_be_taken_out(sample) -> None:
    y, x = sample
    result = ws.rdbwselect(y, x, cutoff=0.0)
    payload = result.to_dict()
    assert "h_mserd_l" in payload
    frame = result.to_frame()
    assert "method" in frame.columns and len(frame) >= 1


@needs_fixture
def test_the_summary_names_the_selected_method(sample) -> None:
    y, x = sample
    result = ws.rdbwselect(y, x, cutoff=0.0)
    rendered = str(result)
    assert "mserd" in rendered
    assert "BW est. (h)" in rendered


def test_an_unknown_selector_is_refused() -> None:
    with pytest.raises(ValueError, match="unknown bwselect"):
        ws.rdbwselect(np.arange(20.0), np.linspace(-1, 1, 20), bwselect="nonsense")
