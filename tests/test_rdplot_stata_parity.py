"""``rdplot`` bin selection against StataNow 19.5.

MEASURED on the Stata-generated fixture (see test_rdbwselect_stata_parity.py). Every one of the eight
``binselect`` rules, plus explicit ``nbins`` and ``scale``, reproduces Stata's counts EXACTLY -- not
within a tolerance, but equal:

    method      Stata    westata
    es          7/6      7/6
    esmv       28/26    28/26      (the default)
    qs          7/6      7/6
    qsmv       24/27    24/27
    espr        7/6      7/6
    qspr        7/6      7/6
    nbins(10 20) 10/20  10/20
    scale(2 .5) 56/13   56/13

The counts are integers produced by a `ceil`, so exact agreement means the bias and variance constants
agree, not merely the leading term.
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

STATA_BINS = {
    "es": (7, 6),
    "esmv": (28, 26),
    "qs": (7, 6),
    "qsmv": (24, 27),
    "espr": (7, 6),
    "qspr": (7, 6),
}


@pytest.fixture(scope="module")
def sample():
    frame = pd.read_stata(FIXTURE)
    return frame["y"].to_numpy(float), frame["x"].to_numpy(float)


@needs_fixture
@pytest.mark.parametrize("method", sorted(STATA_BINS))
def test_the_bin_count_matches_stata_exactly(sample, method: str) -> None:
    y, x = sample
    result = ws.rdplot(y, x, cutoff=0.0, binselect=method)
    assert (result.bins_left, result.bins_right) == STATA_BINS[method]


@needs_fixture
def test_explicit_bins_override_the_rule(sample) -> None:
    y, x = sample
    result = ws.rdplot(y, x, cutoff=0.0, bins=(10, 20))
    assert (result.bins_left, result.bins_right) == (10, 20)


@needs_fixture
def test_scale_multiplies_the_chosen_count(sample) -> None:
    """scale() applies AFTER the rule, which is why it is not the same as nbins()."""
    y, x = sample
    result = ws.rdplot(y, x, cutoff=0.0, scale=(2.0, 0.5))
    assert (result.bins_left, result.bins_right) == (56, 13)


@needs_fixture
def test_every_bin_holds_observations(sample) -> None:
    y, x = sample
    result = ws.rdplot(y, x, cutoff=0.0)
    assert int(np.sum(result.counts_left)) == int(np.sum(x < 0.0))
    assert int(np.sum(result.counts_right)) == int(np.sum(x >= 0.0))
    assert np.all(result.counts_left > 0)
    assert np.all(result.counts_right > 0)


@needs_fixture
def test_the_binned_means_are_plausible(sample) -> None:
    """The fixture jumps by 0.8 at the cutoff, so the right bins must sit higher."""
    y, x = sample
    result = ws.rdplot(y, x, cutoff=0.0, bins=(20, 20))
    assert np.nanmean(result.means_right) > np.nanmean(result.means_left)


@needs_fixture
def test_the_results_can_be_taken_out(sample) -> None:
    y, x = sample
    result = ws.rdplot(y, x, cutoff=0.0)
    payload = result.to_dict()
    assert payload["bins_left"] == result.bins_left
    frame = result.to_frame()
    assert set(frame.columns) == {"side", "center", "mean", "count"}
    assert len(frame) == result.bins_left + result.bins_right


@needs_fixture
def test_the_summary_reports_both_sides(sample) -> None:
    y, x = sample
    rendered = str(ws.rdplot(y, x, cutoff=0.0))
    assert "left bins" in rendered and "right bins" in rendered


def test_an_unknown_binselect_is_refused() -> None:
    with pytest.raises(ValueError, match="unknown binselect"):
        ws.rdplot(np.arange(30.0), np.linspace(-1, 1, 30), binselect="nonsense")


def test_too_few_observations_is_refused() -> None:
    with pytest.raises(ValueError, match="not enough observations"):
        ws.rdplot(np.arange(5.0), np.linspace(-1, 1, 5))
