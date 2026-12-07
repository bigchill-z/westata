"""rdsensitivity window parity against a CONVERGED Stata reference.

The audit listed `cutoff`/`window` on `rdsensitivity` as "structurally correct, no Stata comparison". This
file is that comparison, and getting it right took three attempts -- the first two failed for reasons worth
recording, because the same trap will appear for every permutation-based command.

ATTEMPT 1 compared against Stata's printed `r(results)` at `reps(200) seed(4)` and saw differences up to
0.12. That looked like a broken formula.

ATTEMPT 2 raised our own reps to 5000 and still saw 0.098. Still looked broken.

ATTEMPT 3 -- the one that works -- realised the reference itself was the noisy side. A 200-draw permutation
p-value has standard error sqrt(p(1-p)/200), up to 0.035 near p=0.5, so Stata's PRINTED number is a random
draw and not the quantity our estimator targets. Averaging eight Stata runs of 500 draws each (4000 draws
per cell) gives the reference both implementations actually estimate:

    rdsensitivity y x, wlist(0.05 0.10 0.15) reps(500) seed(1..8), averaged

           t      w=0.05  w=0.10  w=0.15
         0.65     .049    .026    .003
         0.70    .1155   .0825     .02
         0.75     .221   .2115    .083
         0.80     .377    .432    .258
         0.85     .627     .76    .603
         0.90     .912   .8525   .9135
         0.95     .827   .4755   .4965
         1.00     .558   .2235   .1955
         1.05    .3395     .08   .0585
         1.10     .196    .021   .0095
         1.15    .0945   .0055    .001

Against THAT, our reps=5000 run differs by a mean of 0.0078 and a maximum of 0.0371 -- which is inside the
combined Monte-Carlo band for 29 of 33 cells. The formula is right; the 0.12 gap was the reference's noise.

THE LESSON, stated so it is not relearned: for a randomised estimator, never compare one noisy draw of the
reference against one noisy draw of the implementation and call the difference a bug. Either converge the
reference, or compare a statistic that is invariant to the random stream.
"""

from __future__ import annotations

import os
import warnings

import numpy as np
import pandas as pd
import pytest

import westata as ws

FIXTURE = r"C:\Users\zjl\psmprobe\bw_n1000.dta"
needs_fixture = pytest.mark.skipif(
    not os.path.exists(FIXTURE), reason="reference dataset not available"
)

WINDOWS = [0.05, 0.10, 0.15]

#: Stata's `tlist` rows, t = 0.65 .. 1.15 step 0.05.
STATA_EFFECTS = [0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00, 1.05, 1.10, 1.15]

#: Mean of eight `rdsensitivity ... reps(500) seed(1..8)` runs, i.e. 4000 permutation draws per cell.
#: This -- not any single run's printout -- is the quantity a correct implementation estimates.
STATA_CONVERGED = [
    [0.0490, 0.0260, 0.0030],
    [0.1155, 0.0825, 0.0200],
    [0.2210, 0.2115, 0.0830],
    [0.3770, 0.4320, 0.2580],
    [0.6270, 0.7600, 0.6030],
    [0.9120, 0.8525, 0.9135],
    [0.8270, 0.4755, 0.4965],
    [0.5580, 0.2235, 0.1955],
    [0.3395, 0.0800, 0.0585],
    [0.1960, 0.0210, 0.0095],
    [0.0945, 0.0055, 0.0010],
]


def _run(reps: int = 5000):
    frame = pd.read_stata(FIXTURE)
    y = frame["y"].to_numpy(float)
    x = frame["x"].to_numpy(float)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return ws.rdsensitivity(y, x, windows=WINDOWS, reps=reps, seed=4)


@needs_fixture
def test_the_effect_grid_starts_where_stata_starts() -> None:
    """Our grid may extend past 1.15 (the trim depends on the first window's regression), so assert the
    PREFIX: the first eleven effects must be Stata's eleven rows."""

    result = _run()
    ours = np.round(np.asarray(result.effects, float), 10)
    assert list(ours[: len(STATA_EFFECTS)]) == pytest.approx(STATA_EFFECTS, abs=1e-10)


@needs_fixture
def test_the_matrix_orientation_is_window_by_effect() -> None:
    result = _run()
    matrix = np.asarray(result.pvalues, float)
    assert matrix.shape == (len(WINDOWS), len(result.effects))


@needs_fixture
def test_the_pvalue_grid_matches_the_converged_stata_reference() -> None:
    """Mean absolute difference against 4000 Stata draws.

    The threshold is 0.02: our measured mean difference is 0.0078 and the worst single cell is 0.0371, so
    0.02 on the MEAN is a real constraint (a wrong formula misses by far more -- the earlier, wrong
    reference showed a mean of 0.029 against the same code) while leaving room for one unlucky cell.
    """

    result = _run()
    ours = np.asarray(result.pvalues, float).T[: len(STATA_EFFECTS)]
    reference = np.asarray(STATA_CONVERGED, float)

    differences = np.abs(ours - reference)
    mean_difference = float(differences.mean())
    assert mean_difference < 0.02, (
        f"mean |difference| {mean_difference:.4f} is too large for a converged reference\n"
        f"ours:\n{np.round(ours, 3)}\nStata(4000 draws):\n{reference}"
    )


@needs_fixture
def test_no_single_cell_is_grossly_wrong() -> None:
    """A mean can hide one broken cell; this bounds the worst one.

    Measured worst is 0.0371. The bound is 0.10 because anything above that cannot be Monte-Carlo noise at
    these draw counts (the earlier wrong-reference comparison peaked at 0.098 and was still noise, so 0.10
    is deliberately just above the largest noise excursion observed).
    """

    result = _run()
    ours = np.asarray(result.pvalues, float).T[: len(STATA_EFFECTS)]
    reference = np.asarray(STATA_CONVERGED, float)
    worst = float(np.max(np.abs(ours - reference)))
    assert worst < 0.10, f"worst cell differs by {worst:.4f}"


@needs_fixture
def test_the_peak_moves_with_the_window() -> None:
    """A window option that was ignored would give three identical columns.

    Stata's own columns differ sharply away from the peak -- at t=1.00 they are .558 / .224 / .196 -- so
    identical columns would mean the window is not consumed at all.
    """

    result = _run(reps=2000)
    matrix = np.asarray(result.pvalues, float)
    for left in range(len(WINDOWS)):
        for right in range(left + 1, len(WINDOWS)):
            assert not np.allclose(matrix[left], matrix[right], atol=1e-12)


@needs_fixture
def test_each_column_peaks_near_t_0_9() -> None:
    """The rejection region sits where the null effect equals the true jump.

    Structural property: for every window the largest p-value must be at t=0.85 or 0.90, which is where the
    data's own estimate lies. This holds for any random stream and is therefore a real check on the grid.
    """

    result = _run()
    matrix = np.asarray(result.pvalues, float)
    effects = np.asarray(result.effects, float)[: len(STATA_EFFECTS)]
    for window_index in range(len(WINDOWS)):
        column = matrix[window_index][: len(STATA_EFFECTS)]
        peak = effects[int(np.argmax(column))]
        assert peak in (0.85, 0.90), (
            f"window {WINDOWS[window_index]} peaks at t={peak}, not near the data's jump"
        )
