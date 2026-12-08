"""The rdplot / rdmcplot graphing options: ci, hide, shade, plot.

``ci`` used to be declared in the signature and then never read, which this project forbids: an option
that is accepted and ignored reads to a user as "implemented". These tests pin the behaviour down.
"""

from __future__ import annotations

import pathlib

import numpy as np
import pandas as pd
import pytest

import westata as ws

FIXTURE = pathlib.Path(r"C:\Users\zjl\psmprobe\rd_fixture.dta")

needs_fixture = pytest.mark.skipif(
    not FIXTURE.exists(), reason="the Stata-generated RD fixture is not available"
)


def _data():
    frame = pd.read_stata(FIXTURE)
    return frame["y"].to_numpy(float), frame["x"].to_numpy(float)


@needs_fixture
def test_ci_is_actually_computed_and_brackets_every_bin_mean() -> None:
    """``rdplot y x, ci(95)`` must produce intervals, not just accept the option.

    Before this the parameter was in the signature and read by nothing, so every call behaved like
    ``ci(0)``. Each bin's interval has to contain that bin's mean by construction.
    """

    y, x = _data()
    result = ws.rdplot(y, x, cutoff=0.0, order=4, ci=95, plot=False)
    assert result.ci_level == 95.0
    assert result.ci_left is not None and result.ci_right is not None
    for lower, upper, means in (
        (*result.ci_left, result.means_left),
        (*result.ci_right, result.means_right),
    ):
        finite = np.isfinite(lower) & np.isfinite(upper)
        assert finite.any()
        assert np.all(lower[finite] <= means[finite])
        assert np.all(means[finite] <= upper[finite])
        assert np.all(upper[finite] > lower[finite])


@needs_fixture
def test_ci_uses_the_student_t_quantile_not_the_normal_one() -> None:
    """rdplot.ado 714 is ``-invt(N-1, (1-ci/100)/2)``: the BIN's degrees of freedom.

    A normal quantile would make the interval narrower by roughly 4% at N=28 and much more at small
    N, so this recomputes one bin independently.
    """

    from scipy import stats

    y, x = _data()
    result = ws.rdplot(y, x, cutoff=0.0, order=4, ci=95, plot=False)
    left = x < 0.0
    xv, yv = x[left], y[left]
    count = result.bins_left
    edges = np.linspace(float(xv.min()), float(xv.max()), count + 1)
    mask = (xv >= edges[0]) & (xv < edges[1])
    size = int(mask.sum())
    block = yv[mask]
    standard_error = float(np.std(block, ddof=1)) / np.sqrt(size)
    quantile = float(stats.t.ppf(0.975, size - 1))
    expected_lower = float(np.mean(block)) - quantile * standard_error
    expected_upper = float(np.mean(block)) + quantile * standard_error
    assert result.ci_left[0][0] == pytest.approx(expected_lower, rel=1e-12)
    assert result.ci_left[1][0] == pytest.approx(expected_upper, rel=1e-12)
    # and it is genuinely wider than the normal-quantile version
    normal_quantile = float(stats.norm.ppf(0.975))
    assert quantile > normal_quantile


@needs_fixture
def test_ci_zero_means_no_interval() -> None:
    y, x = _data()
    result = ws.rdplot(y, x, cutoff=0.0, order=4, ci=None, plot=False)
    assert result.ci_level == 0.0
    assert result.ci_left is None and result.ci_right is None


@needs_fixture
def test_rdplot_draws_by_default_and_hide_suppresses_it() -> None:
    """``rdplot, hide`` draws nothing; without it Stata opens the graph."""

    y, x = _data()
    shown = ws.rdplot(y, x, cutoff=0.0, order=4)
    assert shown.figure is not None and shown.axis is not None

    hidden = ws.rdplot(y, x, cutoff=0.0, order=4, hide=True)
    assert hidden.figure is None and hidden.axis is None

    suppressed = ws.rdplot(y, x, cutoff=0.0, order=4, plot=False)
    assert suppressed.figure is None and suppressed.axis is None


@needs_fixture
def test_shade_changes_the_interval_layer() -> None:
    """``shade`` draws a band; without it the intervals are capped bars.

    The two produce a different number of artists, which is the observable difference: an error bar
    adds Line2D objects, a filled band adds a PolyCollection.
    """

    y, x = _data()
    bars = ws.rdplot(y, x, cutoff=0.0, order=4, ci=95, shade=False)
    band = ws.rdplot(y, x, cutoff=0.0, order=4, ci=95, shade=True)
    assert len(bars.axis.lines) > len(band.axis.lines)
    assert len(band.axis.collections) > len(bars.axis.collections)


@needs_fixture
def test_rdplot_legend_lists_the_fit_once() -> None:
    """Stata's legend has one "Polynomial fit of order p" entry while drawing two lines."""

    y, x = _data()
    result = ws.rdplot(y, x, cutoff=0.0, order=4, ci=None)
    labels = [text.get_text() for text in result.axis.get_legend().get_texts()]
    assert sum("Polynomial fit" in label for label in labels) == 1
    assert sum("Sample average within bin" in label for label in labels) == 1


def _multi_cutoff():
    generator = np.random.default_rng(7)
    cutoffs = generator.choice([-0.5, 0.0, 0.5], size=600)
    running = cutoffs + generator.uniform(-0.4, 0.4, size=600)
    response = 1.0 + 2.0 * (running - cutoffs) + generator.normal(0, 0.3, size=600)
    return response, running, cutoffs


def test_rdmcplot_draws_one_colour_per_cutoff_and_can_hide() -> None:
    """rdmcplot.ado 481-495: scatter + two fit lines + a dashed xline, all in the cutoff's colour."""

    response, running, cutoffs = _multi_cutoff()
    result = ws.rdmcplot(response, running, cutoffs, order=2)
    assert result.figure is not None
    # three cutoffs x (two fit lines + one axvline) == nine lines
    assert len(result.axis.lines) == 9
    assert len(result.axis.collections) == 3

    hidden = ws.rdmcplot(response, running, cutoffs, order=2, hide=True)
    assert hidden.figure is None and hidden.axis is None


def test_rdmcplot_has_no_ci_layer() -> None:
    """rdmcplot never passes ci() to rdplot, so there is no interval layer to shade."""

    response, running, cutoffs = _multi_cutoff()
    result = ws.rdmcplot(response, running, cutoffs, order=2)
    assert all(plot.ci_level == 0.0 for plot in result.plots)

def test_rdmcplot_layer_switches_follow_the_ado_grid() -> None:
    """rdmcplot.ado 578-586 selects the layers; each switch must remove exactly one.

    Three cutoffs, so a full plot has 6 fit lines + 3 cutoff lines = 9 Line2D and 3 scatters.
    """

    response, running, cutoffs = _multi_cutoff()

    full = ws.rdmcplot(response, running, cutoffs, order=2)
    assert (len(full.axis.lines), len(full.axis.collections)) == (9, 3)

    no_bins = ws.rdmcplot(response, running, cutoffs, order=2, nobins=True)
    assert (len(no_bins.axis.lines), len(no_bins.axis.collections)) == (9, 0)

    no_poly = ws.rdmcplot(response, running, cutoffs, order=2, nopoly=True)
    assert (len(no_poly.axis.lines), len(no_poly.axis.collections)) == (3, 3)

    no_xline = ws.rdmcplot(response, running, cutoffs, order=2, noxline=True)
    assert (len(no_xline.axis.lines), len(no_xline.axis.collections)) == (6, 3)


def test_rdmcplot_noscatter_is_an_alias_for_nobins() -> None:
    """ado 332 groups ``nobins`` and ``noscatter`` together: both mean "no scatter layer"."""

    response, running, cutoffs = _multi_cutoff()
    no_bins = ws.rdmcplot(response, running, cutoffs, order=2, nobins=True)
    no_scatter = ws.rdmcplot(response, running, cutoffs, order=2, noscatter=True)
    assert len(no_bins.axis.collections) == len(no_scatter.axis.collections) == 0


def test_rdmcplot_rejects_noscatter_with_nopoly() -> None:
    """ado 332-333: dropping both the scatter and the lines leaves nothing to draw."""

    response, running, cutoffs = _multi_cutoff()
    with pytest.raises(ValueError, match="cannot be combined with nopoly"):
        ws.rdmcplot(response, running, cutoffs, order=2, noscatter=True, nopoly=True)


def test_rdmcplot_nodraw_draws_nothing() -> None:
    response, running, cutoffs = _multi_cutoff()
    result = ws.rdmcplot(response, running, cutoffs, order=2, nodraw=True)
    assert result.figure is None and result.axis is None


def test_rdmcplot_ci_forwards_to_every_cutoff() -> None:
    """ado 506 passes ``ci()`` to each per-cutoff rdplot call."""

    response, running, cutoffs = _multi_cutoff()
    result = ws.rdmcplot(response, running, cutoffs, order=2, ci=95)
    assert result.ci_level == 95.0
    assert all(plot.ci_level == 95.0 for plot in result.plots)
    assert all(plot.ci_left is not None for plot in result.plots)
    # the interval bands show up as extra collections
    plain = ws.rdmcplot(response, running, cutoffs, order=2)
    assert len(result.axis.collections) > len(plain.axis.collections)
