"""``rdbwdensity`` -- the bandwidth rule ``rddensity`` uses by default.

This was the last open gap in the RD set. The default used to be a rough rule of thumb that gave 0.3708
where Stata gives 0.9992244244, which moved ``f_left`` from 0.5255 to 0.5603.

TRANSCRIBED FROM ``rdbwdensity.ado`` + ``rddensity_fv``. Three details decide whether it reproduces:

1. The triangular kernel weight is SIDE-DEPENDENT: left uses ``1 + x/h``, right uses ``1 - x/h``.
   Applying one formula to both sides makes the right weight GROW away from the cutoff, which shows up
   as ``f_left != f_right`` on a symmetric sample where Stata reports them equal.

2. ``regularize`` clamps the FINAL bandwidths, not just the preliminary ``b``/``c``. Stata's answer on
   this fixture is exactly ``max|x|``, which is the clamp binding -- any implementation where it does
   not bind is wrong, and that equality is how the omission was caught.

3. The clamp uses the GLOBAL ``max|x|``. The fixture's x runs from -0.9979890585 to +0.9992244244, so
   per-side clamps give 0.9979890585 on the left; Stata reports 0.9992244244 on both sides.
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
def test_the_bandwidth_matches_stata(sample) -> None:
    """Stata's r(h) for the fixture: 0.9992244244 on both sides, restricted, p=1."""
    result = rdbwdensity(sample, cutoff=0.0, order=1, fitselect="restricted")
    assert result["f_left"]["bandwidth"] == pytest.approx(0.9992244244, rel=1e-9)
    assert result["f_right"]["bandwidth"] == pytest.approx(0.9992244244, rel=1e-9)


@needs_fixture
def test_the_two_sides_are_equal_on_a_symmetric_sample(sample) -> None:
    """A side-dependent weight error breaks this; it is the check that caught one."""
    result = rdbwdensity(sample, cutoff=0.0, order=1, fitselect="restricted")
    assert result["f_left"]["bandwidth"] == pytest.approx(
        result["f_right"]["bandwidth"], rel=1e-9
    )


@needs_fixture
def test_the_bandwidth_never_exceeds_the_data_range(sample) -> None:
    span = float(np.max(np.abs(sample)))
    for order in (1, 2, 3):
        result = rdbwdensity(sample, cutoff=0.0, order=order, fitselect="restricted")
        for name in ("f_left", "f_right", "f_diff", "f_sum"):
            assert result[name]["bandwidth"] <= span + 1e-12, f"{name} at order {order}"


@needs_fixture
def test_all_four_targets_are_reported(sample) -> None:
    result = rdbwdensity(sample, cutoff=0.0, order=1, fitselect="restricted")
    assert set(result) == {"f_left", "f_right", "f_diff", "f_sum"}
    for entry in result.values():
        assert {"bandwidth", "variance", "bias_squared"} <= set(entry)


@needs_fixture
def test_the_unrestricted_design_also_runs(sample) -> None:
    result = rdbwdensity(sample, cutoff=0.0, order=1, fitselect="unrestricted")
    assert result["f_left"]["bandwidth"] > 0.0
    assert result["f_right"]["bandwidth"] > 0.0


@needs_fixture
@pytest.mark.parametrize("kernel", ["uniform", "triangular", "epanechnikov"])
def test_every_kernel_is_available(sample, kernel) -> None:
    result = rdbwdensity(sample, cutoff=0.0, order=1, kernel=kernel)
    assert np.isfinite(result["f_left"]["bandwidth"])


@needs_fixture
def test_rddensity_default_uses_it(sample) -> None:
    """The whole point: the default path must now land on Stata's numbers."""
    result = ws.rddensity(sample, cutoff=0.0)
    assert result.bandwidth_left == pytest.approx(0.9992244244, rel=1e-9)
    assert result.estimates["f_left"] == pytest.approx(0.5255314800, rel=1e-9)
    assert result.estimates["f_right"] == pytest.approx(0.4847727203, rel=1e-9)


@needs_fixture
def test_an_explicit_bandwidth_still_wins(sample) -> None:
    result = ws.rddensity(sample, cutoff=0.0, bandwidth=(0.5, 0.5))
    assert result.bandwidth_left == pytest.approx(0.5, rel=1e-12)


def test_an_unknown_kernel_is_refused() -> None:
    with pytest.raises(ValueError, match="unknown kernel"):
        rdbwdensity(np.linspace(-1, 1, 100), kernel="gaussian")
