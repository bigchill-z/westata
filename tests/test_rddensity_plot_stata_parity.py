"""The ``plot`` / ``genvars`` feature of ``rddensity`` against real Stata output.

CAPTURED from StataNow 19 (StataMP-64) with ``lpdensity`` 3.0.1, on

    use rdrobust_senate.dta, clear
    rddensity margin, plot genvars(rd)

The 20 stored grid rows below are Stata's own ``rd_grid``/``rd_f``/``rd_cil``/``rd_cir``
from ``list``. They pin down three things that reading the ado alone did not settle:

1. THE GRID SPACING. Each side puts ``plot_n`` points on ``[c - 3h, c]`` and
   ``[c, c + 3h]`` with step ``3h / (plot_n - 1)``, so the outermost point lands
   exactly on ``+/- 3h``. Verified: left step 6.6137028 = 59.523325/9, right step
   9.0395955 = 81.356359/9. Dividing by ``plot_n`` instead (as ``rangen``'s default
   endpoint handling invites) shifts every point by one step.
2. THE CUTOFF APPEARS TWICE, AND WITH DIFFERENT VALUES: 0.022189 then 0.018038.
   The first row is the LEFT limit and the second the RIGHT limit. The ado's group
   flag is ``grid >= c``, which would return the right value twice; the positional
   split is what actually reproduces Stata and what draws the vertical jump.
3. THE CURVE IS NOT A DERIVATIVE OF THE TEST FIT. ``lpdensity`` runs its own local
   polynomial AT EACH GRID POINT, separately on each side, on the empirical CDF,
   rescaled by ``N_side / (N_l + N_r - 1)``.

The senate data file is external, so the parity tests skip when it is absent.
"""

from __future__ import annotations

import pathlib

import numpy as np
import pytest

import westata as ws

SENATE = pathlib.Path(
    r"D:\DeskBox\文件夹\计量经济学\python实现\data\rdrobust_senate.dta"
)

needs_senate = pytest.mark.skipif(
    not SENATE.exists(), reason="the rdrobust_senate dataset is not available"
)

#: Stata's own stored ``rd_*`` variables, in the order the ado writes them.
STATA_GRID = [
    -59.523325, -52.909622, -46.295919, -39.682217, -33.068514,
    -26.454811, -19.841108, -13.227406, -6.6137028, 0.0,
    0.0, 9.0395955, 18.079191, 27.118786, 36.158382,
    45.197977, 54.237573, 63.277168, 72.316764, 81.356359,
]
STATA_F = [
    0.00076938, 0.00156228, 0.00245578, 0.00359919, 0.0050686,
    0.00701413, 0.00958689, 0.01292436, 0.01716101, 0.02218916,
    0.01803763, 0.01373673, 0.01046689, 0.00777473, 0.00541858,
    0.00354726, 0.00233869, 0.00170299, 0.00127194, 0.00161492,
]
STATA_CIL = [
    0.00021412, 0.00089407, 0.00165317, 0.00251991, 0.00378659,
    0.00565326, 0.0077449, 0.01096045, 0.01551673, 0.01546344,
    0.01367656, 0.01236836, 0.00888346, 0.00660027, 0.00452182,
    0.00223729, 0.00139163, 0.00114954, 0.00080731, 0.00026661,
]
STATA_CIR = [
    0.0011124, 0.00209009, 0.00312669, 0.00420609, 0.00572642,
    0.00783196, 0.0102247, 0.01373593, 0.01865007, 0.02790838,
    0.02259886, 0.01477731, 0.01106135, 0.00856629, 0.00624769,
    0.00362522, 0.00249968, 0.00215071, 0.00170724, 0.00097511,
]
#: Stata's own bandwidths for this run, so the curve is tested apart from the selector.
STATA_H_LEFT = 19.841108318988905
STATA_H_RIGHT = 27.118786434580464


@pytest.fixture(autouse=True)
def _release_figures():
    """Close every figure a test leaves open, so later tests see a clean pyplot.

    Without this, the figures accumulate and the second test in the file reads
    BACK the first test's stored grid -- exactly the ordering dependency that made
    the grid test pass alone and fail in the file.
    """

    yield
    import matplotlib.pyplot as plt

    plt.close("all")


@pytest.fixture(scope="module")
def margin():
    import pandas as pd

    return pd.read_stata(SENATE, convert_categoricals=False)["margin"].to_numpy(float)


@needs_senate
def test_the_grid_reproduces_stata_the_left_side_exactly(margin) -> None:
    """Every left grid point must land on Stata's, to its printed precision."""

    result = ws.rddensity(
        margin, bandwidth=(STATA_H_LEFT, STATA_H_RIGHT), plot=True, hide=True
    )
    grid = result.plot_frame()["grid"].to_numpy()
    assert grid.size == 20
    np.testing.assert_allclose(grid[:10], STATA_GRID[:10], rtol=0, atol=1e-6)


@needs_senate
def test_the_density_curve_reproduces_stata(margin) -> None:
    """Both sides must now match Stata, because the bandwidth gap is closed.

    The 0.034% ``h_r`` gap this test used to tolerate came from ``rdbwdensity``
    using ``np.linalg.pinv`` where Stata uses ``invsym``; with the SWEEP inverse the
    four bandwidth targets reproduce to 1e-12 and the right-hand curve is exact too.
    """

    result = ws.rddensity(
        margin, bandwidth=(STATA_H_LEFT, STATA_H_RIGHT), plot=True, hide=True
    )
    frame = result.plot_frame()
    np.testing.assert_allclose(frame["f"].to_numpy()[:10], STATA_F[:10], rtol=1e-5)
    np.testing.assert_allclose(frame["f"].to_numpy()[10:], STATA_F[10:], rtol=1e-4)


@needs_senate
def test_the_cutoff_rows_hold_the_left_then_right_limit(margin) -> None:
    """Row 9 is the left limit (0.022189), row 10 the right one (0.018038).

    Both carry ``group = 1`` because Stata's flag is ``grid >= c``, yet the VALUES
    differ -- a right-only grouping would repeat 0.018038 twice.
    """

    result = ws.rddensity(
        margin, bandwidth=(STATA_H_LEFT, STATA_H_RIGHT), plot=True, hide=True
    )
    frame = result.plot_frame()
    assert frame["grid"].iloc[9] == 0.0
    assert frame["grid"].iloc[10] == 0.0
    assert frame["f"].iloc[9] == pytest.approx(0.022189, abs=1e-5)
    assert frame["f"].iloc[10] == pytest.approx(0.018038, abs=1e-4)
    assert frame["group"].iloc[9] == 1
    assert frame["group"].iloc[10] == 1


@needs_senate
def test_the_confidence_band_reproduces_stata(margin) -> None:
    """The band reproduces Stata's per-point influence-function variance.

    Two mappings had to be found by measurement:

    1. the band is built from the q-fit (q = p + 1, the bias-corrected order), not
       from the p-fit -- using p gave a uniform 0.75x;
    2. the influence function weights the UNIQUE values by their frequencies
       (``A = xp * Kh * freq``) and then expands the centred running sums with
       ``rddensity_rep``; treating每 observation as its own unique value left the band
       ~1000x too narrow, and no ``weights_normal`` multiplier repaired it.
    """

    result = ws.rddensity(
        margin, bandwidth=(STATA_H_LEFT, STATA_H_RIGHT), plot=True, hide=True
    )
    frame = result.plot_frame()
    np.testing.assert_allclose(frame["cil"].to_numpy()[:10], STATA_CIL[:10], rtol=5e-3)
    np.testing.assert_allclose(frame["cir"].to_numpy()[:10], STATA_CIR[:10], rtol=5e-3)


@needs_senate
def test_plot_false_stores_no_grid(margin) -> None:
    """Stata only builds the grid when the plotting feature is switched on."""

    result = ws.rddensity(margin)
    assert result.plot_data is None
    with pytest.raises(ValueError, match="plot=True"):
        result.plot_frame()
    with pytest.raises(ValueError, match="plot=True"):
        result.plot()


def test_the_default_end_to_end_run_returns_a_figure() -> None:
    """``rddensity(x, plot=True)`` must draw without the caller touching matplotlib."""

    rng = np.random.default_rng(20261212)
    running = np.concatenate([rng.normal(-0.4, 0.35, 400), rng.normal(0.4, 0.35, 400)])
    result = ws.rddensity(running, cutoff=0.0, plot=True)
    assert result.figure is not None
    assert result.axis is not None
    frame = result.plot_frame()
    assert len(frame) == 20
    # both cutoff copies present, left limit first
    assert (frame["grid"] == 0.0).sum() == 2
    assert frame["group"].iloc[9] == 1


def test_hide_suppresses_the_figure_but_keeps_the_grid() -> None:
    """The counterpart of Stata's ``hide``: numbers yes, graph no."""

    rng = np.random.default_rng(7)
    running = np.concatenate([rng.normal(-0.5, 0.3, 300), rng.normal(0.5, 0.3, 300)])
    result = ws.rddensity(running, plot=True, hide=True)
    assert result.figure is None
    assert result.plot_data is not None


def test_plot_grid_and_plot_n_reach_the_stored_grid() -> None:
    """``plot_n(5, 7)`` must give 5 + 7 rows, not silently the default 20."""

    rng = np.random.default_rng(11)
    running = np.concatenate([rng.normal(-0.5, 0.3, 300), rng.normal(0.5, 0.3, 300)])
    result = ws.rddensity(running, plot=True, hide=True, plot_n=(5, 7))
    frame = result.plot_frame()
    assert len(frame) == 12
    assert (frame["grid"] == 0.0).sum() == 2


def test_plot_range_overrides_the_three_bandwidth_span() -> None:
    """``plot_range(a, b)`` replaces the default ``[c - 3h_l, c + 3h_r]``."""

    rng = np.random.default_rng(13)
    running = np.concatenate([rng.normal(-0.5, 0.3, 300), rng.normal(0.5, 0.3, 300)])
    result = ws.rddensity(running, plot=True, hide=True, plot_range=(-2.0, 2.5))
    frame = result.plot_frame()
    assert frame["grid"].iloc[0] == pytest.approx(-2.0, abs=1e-9)
    assert frame["grid"].iloc[-1] == pytest.approx(2.5, abs=1e-9)


def test_plot_survives_an_unavailable_interactive_backend() -> None:
    """A broken Tk must not turn ``plot=True`` into a crash; it falls back to Agg.

    This is not hypothetical: on this host ``plt.subplots`` raised
    ``_tkinter.TclError: Can't find a usable init.tcl`` whenever a second figure was
    requested, which made the REST OF THIS FILE fail in an order-dependent way.
    """

    rng = np.random.default_rng(23)
    running = np.concatenate([rng.normal(-0.5, 0.3, 300), rng.normal(0.5, 0.3, 300)])
    first = ws.rddensity(running, plot=True)
    second = ws.rddensity(running, plot=True)
    for result in (first, second):
        assert result.figure is not None
        # A figure with no rendering canvas could not be shown or saved.
        assert hasattr(result.figure.canvas, "print_png")


def test_unknown_ci_and_est_types_are_refused() -> None:
    """The option vocabularies are Stata's; anything else is a caller error."""

    rng = np.random.default_rng(17)
    running = np.concatenate([rng.normal(-0.5, 0.3, 300), rng.normal(0.5, 0.3, 300)])
    result = ws.rddensity(running, plot=True, hide=True)
    with pytest.raises(ValueError, match="est_type"):
        result.plot(est_type="markers")
    with pytest.raises(ValueError, match="ci_type"):
        result.plot(ci_type="band")


#: The bars Stata builds for this sample: 25 left cells of 2.380933 and 26 right
#: cells of 3.129091, from ``hist_n = ceil(min(sqrt(N_side), 10*log10(N_side)))``
#: on the counts INSIDE the histogram range (620 and 675).
STATA_HIST_BINS = (25, 26)
STATA_HIST_WIDTH_LEFT = 2.3809330025704822
STATA_HIST_WIDTH_RIGHT = 3.129090742451592
STATA_HIST_HEIGHT_MAX = 0.019942608354467383


@needs_senate
def test_the_histogram_reproduces_stata_bars(margin) -> None:
    """The bar count, widths and heights follow the ado's own histogram.

    THE DENOMINATOR IS THE TRAP. ``rddensity.ado`` 1275 divides each cell count by
    ``N_l' + `N_r'`` -- the FULL-SAMPLE side counts (640 + 750 = 1390), not the
    in-range counts (620 + 675 = 1295) that decide how many bins there are. Using
    the in-range counts makes every bar 7.3% too tall, which is visible but easy
    to mistake for a rounding difference.
    """

    result = ws.rddensity(
        margin, bandwidth=(STATA_H_LEFT, STATA_H_RIGHT), plot=True, hide=True
    )
    hist = result.hist_frame()
    assert len(hist) == sum(STATA_HIST_BINS)
    assert (hist["hist_group"] == 0).sum() == STATA_HIST_BINS[0]
    assert (hist["hist_group"] == 1).sum() == STATA_HIST_BINS[1]
    # rel=1e-8, not 1e-12: the width is (c - range_l) / n_l, so it inherits the
    # 1.8e-9 relative difference between the bandwidth passed in here and the one
    # Stata's selector printed.
    assert hist["hist_width"].iloc[0] == pytest.approx(STATA_HIST_WIDTH_LEFT, rel=1e-8)
    assert hist["hist_width"].iloc[-1] == pytest.approx(STATA_HIST_WIDTH_RIGHT, rel=1e-8)
    # Same 1.8e-9 bandwidth offset as the width above; the height is a count
    # divided by a width, so it moves by the same relative amount.
    assert hist["hist_height"].max() == pytest.approx(STATA_HIST_HEIGHT_MAX, rel=1e-7)


@needs_senate
def test_the_histogram_cells_tile_the_range_and_stop_at_the_cutoff(margin) -> None:
    """Left cells end at the cutoff, right cells start there, and nothing gaps.

    This is what makes the bars a histogram rather than a set of floating boxes:
    each cell's right end is the next cell's left end, the last left end is
    exactly ``c``, and the first right end is exactly ``c``.
    """

    result = ws.rddensity(
        margin, bandwidth=(STATA_H_LEFT, STATA_H_RIGHT), plot=True, hide=True
    )
    hist = result.hist_frame()
    ends_l = hist["hist_endl"].to_numpy()
    ends_r = hist["hist_endr"].to_numpy()
    np.testing.assert_allclose(ends_r[:-1], ends_l[1:], rtol=0, atol=1e-9)
    assert ends_r[STATA_HIST_BINS[0] - 1] == pytest.approx(0.0, abs=1e-9)
    assert ends_l[STATA_HIST_BINS[0]] == pytest.approx(0.0, abs=1e-9)


@needs_senate
def test_the_histogram_can_be_switched_off_like_nohistogram(margin) -> None:
    """``histogram=False`` is Stata's ``nohistogram``: grid yes, bars no."""

    result = ws.rddensity(
        margin,
        bandwidth=(STATA_H_LEFT, STATA_H_RIGHT),
        plot=True,
        hide=True,
        histogram=False,
    )
    assert result.plot_frame()["grid"].size == 20
    with pytest.raises(ValueError, match="histogram=False"):
        result.hist_frame()


@needs_senate
def test_hist_n_and_hist_width_reach_the_bars(margin) -> None:
    """The two histogram options override the default cell count and width.

    ``hist_width`` alone is the interesting case: the ado (1187-1207) keeps the
    supplied width and DERIVES the bin count from it, while supplying ``hist_n``
    alongside makes the width be ignored and recomputed from the count.
    """

    by_count = ws.rddensity(
        margin,
        bandwidth=(STATA_H_LEFT, STATA_H_RIGHT),
        plot=True,
        hide=True,
        hist_n=(4, 5),
    )
    hist = by_count.hist_frame()
    assert (hist["hist_group"] == 0).sum() == 4
    assert (hist["hist_group"] == 1).sum() == 5

    by_width = ws.rddensity(
        margin,
        bandwidth=(STATA_H_LEFT, STATA_H_RIGHT),
        plot=True,
        hide=True,
        hist_width=(5.0, 5.0),
    )
    hist = by_width.hist_frame()
    assert hist["hist_width"].iloc[0] == pytest.approx(5.0)
    # ceil(59.523325 / 5) = 12 on the left, ceil(81.356359 / 5) = 17 on the right.
    assert (hist["hist_group"] == 0).sum() == 12
    assert (hist["hist_group"] == 1).sum() == 17


@needs_senate
def test_the_graph_draws_statas_frame_not_the_house_style(margin) -> None:
    """The plot reproduces Stata's frame: two spines, dashed grid, its own colours.

    Measured off the reference PNG (``stata_rddensity.png``): no top or right
    spine, grid at ``#f0f0f0``, ticks only at -50/0/50/100 and 0/.01/.02/.03, and
    pure red/blue for the two sides. The house style would have added a full box
    and a grey grid, which is what this guards against.
    """

    result = ws.rddensity(
        margin, bandwidth=(STATA_H_LEFT, STATA_H_RIGHT), plot=True
    )
    axis = result.axis
    assert not axis.spines["top"].get_visible()
    assert not axis.spines["right"].get_visible()
    assert axis.spines["left"].get_visible() and axis.spines["bottom"].get_visible()
    labels = [text.get_text() for text in axis.get_xticklabels()]
    assert labels == ["-50", "0", "50", "100"]
    assert [text.get_text() for text in axis.get_yticklabels()] == ["0", ".01", ".02", ".03"]


@needs_senate
def test_the_drawn_bars_carry_the_histogram_heights(margin) -> None:
    """The bars on the axes are the stored histogram, split red left / blue right."""

    result = ws.rddensity(
        margin, bandwidth=(STATA_H_LEFT, STATA_H_RIGHT), plot=True
    )
    hist = result.hist_frame()
    bars = [patch for patch in result.axis.patches if hasattr(patch, "get_height")]
    assert len(bars) == len(hist)
    heights = sorted(patch.get_height() for patch in bars)
    np.testing.assert_allclose(heights, np.sort(hist["hist_height"].to_numpy()), rtol=1e-12)


@needs_senate
def test_all_four_bandwidth_targets_match_stata(margin) -> None:
    """The selector's four targets, at Stata's full precision.

    THIS IS THE REGRESSION GUARD FOR ``invsym``. ``rdbwdensity`` used
    ``np.linalg.pinv`` while Stata uses the symmetric SWEEP inverse; on the pilot
    Gram matrix (condition number 4.5e13) the two disagree enough to shift
    ``h_right`` by 5.4e-4 and ``h_diff`` -- which IS the selected ``comb`` right
    bandwidth -- by -3.4e-4. Reverting to ``pinv`` makes every assertion below fail.
    """

    from westata.estimators.rdbwdensity import rdbwdensity

    selection = rdbwdensity(
        np.sort(margin), cutoff=0.0, order=2, fitselect="unrestricted",
        kernel="triangular", vce="jackknife", bwselect="comb",
        masspoints=True, regularize=True,
    )
    targets = {
        "f_left": 19.84110835474197,
        "f_right": 27.56882822445502,
        "f_diff": 27.11878643457926,
        "f_sum": 19.53120253960319,
    }
    for name, expected in targets.items():
        np.testing.assert_allclose(
            selection[name]["bandwidth"], expected, rtol=1e-9,
            err_msg=f"{name} no longer reproduces Stata (check the invsym path)",
        )
    # `comb` takes f_diff on the right and f_left on the left for this sample.
    assert selection["selected"]["bandwidth_right"] == pytest.approx(27.11878643457926, rel=1e-9)


@needs_senate
def test_senate_binomial_windows_and_cutoff_limits(margin):
    result = ws.rddensity(margin, cutoff=0.0, plot=True, hide=True)
    rows = result.binomial
    assert [(r["count_left"], r["count_right"]) for r in rows] == [
        (8, 12), (17, 25), (25, 34), (45, 47), (51, 55),
        (66, 65), (79, 71), (94, 86), (105, 94), (115, 107),
    ]
    assert [round(r["pvalue"], 4) for r in rows] == [
        .5034, .2800, .2976, .9170, .7709, 1., .5678, .6020, .4785, .6386,
    ]
    _, axis = result.plot()
    lines = {line.get_label(): line for line in axis.lines}
    for side, idx, row in [("left", -1, 9), ("right", 0, 10)]:
        line = lines[f"Density estimate, {side}"]
        assert line.get_xdata()[idx] == 0
        assert line.get_ydata()[idx] == result.plot_frame()["f"].iloc[row]
