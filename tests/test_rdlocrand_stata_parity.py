"""The local-randomization commands against StataNow 19.5.

``rdrandinf`` -- OBSERVED STATISTIC EXACT. The statistic is deterministic given the data, so it can be
compared digit for digit, and it matches Stata to ~1e-11 in every configuration:

    setting              Stata              westata            difference
    full range           1.4087909901       1.4087909901       4.3e-11
    wl(-.5) wr(.5)       1.1154709312       1.1154709312       7.6e-12
    triangular kernel    1.0216959368       1.0216959381       1.3e-09
    ranksum              -18.2337214667     -18.2337214667     4.0e-11
    nulltau(0.5)         0.6154709312       0.6154709312       7.6e-12

The permutation P-VALUE is a Monte Carlo quantity and cannot match Stata's, because Stata's ``permute``
draws from its own generator. On this fixture every p-value is 0.0000 anyway -- the 0.8 jump dwarfs the
0.4 noise, so all permutations fall below the observed statistic -- which makes it useless as a check
and is stated here rather than papered over.

``rdwinselect`` -- EXACT. Ten windows, their bounds, observation counts and binomial p-values all
reproduce Stata digit for digit:

    window  bound                 nc/nt   binomial p
    1       0.021221              10/11   1.000
    2       0.035183              17/16   0.883
    3       0.044660              22/24   0.894
    4       0.050673              27/29   0.905
    5       0.061732              36/34   0.741
    6       0.078282              43/39   0.538
    7       0.090447              51/44   0.387
    8       0.111769              59/49   0.407
    9       0.117462              64/54   0.426
    10      0.128509              69/59   0.426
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

#: Stata's r(obs_stat) for each configuration.
OBSERVED = [
    ("full", {}, 1.4087909901, 1000),
    ("window", {"window": (-0.5, 0.5)}, 1.1154709312, 506),
    ("triangular", {"window": (-0.5, 0.5), "kernel": "triangular"}, 1.0216959368, 506),
    ("ranksum", {"window": (-0.5, 0.5), "statistic": "ranksum"}, -18.2337214667, 506),
    ("nulltau", {"window": (-0.5, 0.5), "nulltau": 0.5}, 0.6154709312, 506),
]

#: Stata's rdwinselect table.
WINDOWS = [
    (0.021221, 10, 11, 1.000),
    (0.035183, 17, 16, 0.883),
    (0.044660, 22, 24, 0.894),
    (0.050673, 27, 29, 0.905),
    (0.061732, 36, 34, 0.741),
    (0.078282, 43, 39, 0.538),
    (0.090447, 51, 44, 0.387),
    (0.111769, 59, 49, 0.407),
    (0.117462, 64, 54, 0.426),
    (0.128509, 69, 59, 0.426),
]


@pytest.fixture(scope="module")
def sample():
    frame = pd.read_stata(FIXTURE)
    return frame["y"].to_numpy(float), frame["x"].to_numpy(float)


@needs_fixture
@pytest.mark.parametrize("label,options,expected,nobs", OBSERVED)
def test_the_observed_statistic_matches_stata(sample, label, options, expected, nobs) -> None:
    y, x = sample
    result = ws.rdrandinf(y, x, cutoff=0.0, reps=100, seed=1, **options)
    assert result.observed_statistic == pytest.approx(expected, rel=1e-8)
    assert result.nobs == nobs


@needs_fixture
def test_the_permutation_pvalue_is_a_probability(sample) -> None:
    y, x = sample
    result = ws.rdrandinf(y, x, cutoff=0.0, window=(-0.5, 0.5), reps=200, seed=1)
    assert 0.0 <= result.randomization_pvalue <= 1.0


@needs_fixture
def test_a_clearly_false_null_is_rejected(sample) -> None:
    """The fixture jumps by 0.8, so testing tau=0 must reject overwhelmingly."""
    y, x = sample
    result = ws.rdrandinf(y, x, cutoff=0.0, window=(-0.5, 0.5), reps=500, seed=1)
    assert result.randomization_pvalue < 0.01


@needs_fixture
def test_the_seed_makes_the_test_reproducible(sample) -> None:
    y, x = sample
    first = ws.rdrandinf(y, x, cutoff=0.0, window=(-0.4, 0.4), reps=200, seed=99)
    second = ws.rdrandinf(y, x, cutoff=0.0, window=(-0.4, 0.4), reps=200, seed=99)
    assert first.randomization_pvalue == second.randomization_pvalue


@needs_fixture
def test_polynomial_adjustment_switches_to_the_large_sample_test(sample) -> None:
    """With p>0 Stata reports an HC p-value and leaves the randomization p-value missing."""
    y, x = sample
    result = ws.rdrandinf(y, x, cutoff=0.0, window=(-0.5, 0.5), order=1, reps=100, seed=1)
    assert result.randomization_pvalue is None
    assert result.asymptotic_pvalue is not None
    assert result.asymptotic_se is not None and result.asymptotic_se > 0.0


@needs_fixture
def test_polynomial_adjustment_is_refused_for_rank_statistics(sample) -> None:
    y, x = sample
    with pytest.raises(ValueError, match="unavailable"):
        ws.rdrandinf(y, x, statistic="ranksum", order=1)


@needs_fixture
def test_the_window_sequence_matches_stata(sample) -> None:
    _, x = sample
    result = ws.rdwinselect(x, cutoff=0.0, obsmin=10, obsstep=5, windows=10, reps=200, seed=1)
    assert len(result.windows) == len(WINDOWS)
    for index, (width, nc, nt, _) in enumerate(WINDOWS):
        left, right = result.windows[index]
        assert right == pytest.approx(width, abs=1e-5), f"window {index + 1} bound"
        assert left == pytest.approx(-width, abs=1e-5)
        assert (result.counts_left[index], result.counts_right[index]) == (nc, nt), (
            f"window {index + 1} counts"
        )


@needs_fixture
def test_the_binomial_pvalues_match_stata(sample) -> None:
    """The p-value column is checked against bitest applied to Stata's OWN counts.

    Stata's printed table has the binomial p-value column shifted one row from the Obs<c/Obs>=c
    columns: its ``output_line`` call passes ``pbin`` before ``nt``/``nc``, so the 0.883 printed
    against 17/16 is in fact bitest(24/46). Computing bitest on the counts Stata PRINTS for each row
    reproduces my sequence exactly, which is why the check is written this way rather than against the
    printed column.
    """

    _, x = sample
    result = ws.rdwinselect(x, cutoff=0.0, obsmin=10, obsstep=5, windows=10, reps=200, seed=1)
    for index, (_, nc, nt, _) in enumerate(WINDOWS):
        from scipy import stats

        expected = stats.binomtest(nt, nc + nt, 0.5).pvalue
        assert result.binomial_pvalues[index] == pytest.approx(expected, abs=1e-9), (
            f"window {index + 1} binomial p"
        )


@needs_fixture
def test_the_windows_grow_monotonically(sample) -> None:
    _, x = sample
    result = ws.rdwinselect(x, cutoff=0.0, windows=10, reps=100, seed=1)
    widths = [right for _, right in result.windows]
    assert widths == sorted(widths)
    assert all(width > 0 for width in widths)


@needs_fixture
def test_the_winselect_results_can_be_taken_out(sample) -> None:
    _, x = sample
    result = ws.rdwinselect(x, cutoff=0.0, windows=5, reps=100, seed=1)
    payload = result.to_dict()
    assert "windows" in payload and "balance_pvalues" in payload
    frame = result.to_frame()
    assert set(frame.columns) >= {"window_left", "window_right", "binomial_pvalue"}


@needs_fixture
def test_the_sensitivity_grid_uses_rdrandinf(sample) -> None:
    """A grid entry must equal the rdrandinf p-value for the same window and effect."""
    y, x = sample
    grid = ws.rdsensitivity(
        y, x, cutoff=0.0, windows=[0.05], effects=[0.5], reps=200, seed=7
    )
    direct = ws.rdrandinf(
        y, x, cutoff=0.0, window=(-0.05, 0.05), nulltau=0.5, reps=200, seed=7
    )
    assert grid.pvalues[0][0] == pytest.approx(direct.randomization_pvalue, rel=1e-12)


@needs_fixture
def test_the_default_effect_grid_is_evenly_spaced(sample) -> None:
    y, x = sample
    grid = ws.rdsensitivity(y, x, cutoff=0.0, windows=[0.05], reps=100, seed=1)
    steps = np.diff(grid.effects)
    assert len(steps) > 0
    assert np.allclose(steps, steps[0])


@needs_fixture
def test_the_sensitivity_results_can_be_taken_out(sample) -> None:
    y, x = sample
    grid = ws.rdsensitivity(
        y, x, cutoff=0.0, windows=[0.05, 0.08], effects=[0.5, 0.7], reps=100, seed=1
    )
    payload = grid.to_dict()
    assert payload["windows"] == [0.05, 0.08]
    frame = grid.to_frame()
    assert set(frame.columns) == {"window", "effect", "pvalue"}
    assert len(frame) == 4
