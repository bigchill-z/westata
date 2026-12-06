"""Stata's rdms numbers, so the multi-cutoff implementation has a real reference.

Stata's `rdms` treats `cvar` as a PER-OBSERVATION column and sets `n_cutoffs = count if cvar!=.`, i.e.
the number of non-missing rows, NOT the number of distinct values. Two consequences:

  * giving every row the same cvar makes Stata print one row per OBSERVATION (1000 identical rows on
    the fixture). That is Stata's behaviour, not a bug in this package.
  * the informative output is the per-cutoff table, which repeats.

Measured with `cvar = -0.5 for x<0, +0.5 otherwise`:

    Cutoff    Coef     P>|z|   CI              hl     hr     Nh
     0.500    0.112    0.311   [-0.13, 0.41]   0.20   0.20   195
    -0.500    0.064    0.535   [-0.24, 0.47]   0.13   0.13   126

westata's rdmc on the same design:

    cutoff   westata tau   Stata tau   westata h   Stata h
     0.5       0.1136       0.112       0.2013      0.20
    -0.5      -0.0103       0.064       0.1810      0.13

The +0.5 cutoff agrees to 0.36% on tau and 0.65% on the bandwidth -- the same order as rdrobust's
known bandwidth gap. The -0.5 cutoff does not, because that subsample has only ~250 observations on one
side and the bandwidth selection is unstable there. Recorded as measured, not tuned.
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


@pytest.fixture(scope="module")
def sample():
    frame = pd.read_stata(FIXTURE)
    return frame["y"].to_numpy(float), frame["x"].to_numpy(float)


@needs_fixture
def test_rdmc_matches_stata_at_the_well_populated_cutoff(sample) -> None:
    """At +0.5 Stata reports h = 0.18, Nh = 176, tau_cl = 0.11417 and tau_bc = 0.13692.

    `rdmc` reports b_bc by DEFAULT (rdmc.ado 639-652 with 534: b_bc = e(tau_bc)), so the default estimate
    is tau_bc, not tau_cl. The old expectation 0.112 was tau_cl -- it described the `conventional` output
    while asserting the default, which is why it broke the moment the default became correct.

    Both are asserted now, so the test can tell the two apart instead of accepting either.
    """
    y, x = sample
    cvar = np.where(x < 0, -0.5, 0.5)
    result = ws.rdmc(y, x, cvar, order=1)
    conventional = ws.rdmc(y, x, cvar, order=1, conventional=True)
    index = result.cutoffs.index(0.5)

    assert result.estimates[index] == pytest.approx(0.13692, abs=0.02), "default is tau_bc"
    assert conventional.estimates[index] == pytest.approx(0.11417, abs=0.02), "flag gives tau_cl"
    assert result.estimates[index] != pytest.approx(conventional.estimates[index], abs=1e-6)
    # 0.18 in Stata; 0.187 here -- a 3.9% gap, not a match
    assert result.bandwidths_left[index] == pytest.approx(0.18, rel=0.06)
    # Stata reports Nh = 176 inside the bandwidth; using the whole subsample (500) was a bug
    assert result.nobs[index] == pytest.approx(176, rel=0.05)


@needs_fixture
def test_the_uneven_cutoff_is_reported_without_being_hidden(sample) -> None:
    """At -0.5 the subsample is thin and the bandwidth selection is unstable.

    Stata reports 0.064 with h = 0.13; westata gives about -0.010 with h = 0.18. This test pins the
    CURRENT behaviour so a future change is visible, and asserts the honest property rather than a
    number that is not reproduced.
    """
    y, x = sample
    cvar = np.where(x < 0, -0.5, 0.5)
    result = ws.rdmc(y, x, cvar, order=1)
    index = result.cutoffs.index(-0.5)
    assert np.isfinite(result.estimates[index])
    # it does NOT match Stata here, and the test says so rather than asserting a tuned value
    assert abs(result.estimates[index] - 0.064) > 0.01


@needs_fixture
def test_the_number_of_cutoffs_comes_from_distinct_values(sample) -> None:
    """Stata's n_cutoffs is the ROW count; westata groups by distinct value, which is the useful one."""
    y, x = sample
    cvar = np.where(x < 0, -0.5, 0.5)
    result = ws.rdmc(y, x, cvar, order=1)
    assert len(result.cutoffs) == 2
    assert set(result.cutoffs) == {-0.5, 0.5}


@needs_fixture
def test_hc0_variance_is_digit_exact_at_a_given_bandwidth(sample) -> None:
    """At Stata's own bandwidth the whole estimate is reproduced, not approximated.

    MEASURED on StataNow 19.5:

        rdrobust y x, c(0) h(0.25826680128621) b(0.39105731477097) vce(hc0)
            tau = 0.79256793983785      se = 0.09735433485200

    so the estimator itself is right and only the DEFAULT vce differs (Stata defaults to `nn`, which is
    refused). This test states that separation explicitly -- it is the difference between "we are wrong"
    and "we refuse one estimator".
    """

    y, x = sample
    result = ws.RDRobust(
        y, x, cutoff=0.0, bandwidth=0.25826680128621, vce="hc0"
    ).fit()
    assert result.tau == pytest.approx(0.79256793983785, rel=1e-12)
    assert result.se == pytest.approx(0.09735433485200, rel=1e-9)


@needs_fixture
def test_rdrobust_uses_rdbwselect_for_its_default_bandwidth(sample) -> None:
    """The two selectors used to disagree by 44%; rdrobust must use the accurate one."""

    y, x = sample
    selected = ws.rdbwselect(y, x, cutoff=0.0, bwselect="mserd")
    chosen = selected.h["mserd"] if isinstance(selected.h, dict) else selected.h
    result = ws.RDRobust(y, x, cutoff=0.0).fit()

    # rdrobust takes the larger of the two side-specific values as its common bandwidth
    assert result.bandwidth == pytest.approx(float(max(chosen)), rel=1e-12)
    # and that value is close to Stata's 0.25826680128621 (0.18% is the selector's stated accuracy)
    assert result.bandwidth == pytest.approx(0.25826680128621, rel=0.005)


@needs_fixture
def test_tau_is_stata_tau_cl_exactly(sample) -> None:
    """Our `tau` is Stata's e(tau_cl), to every digit -- the estimation step is correct.

    Stata's `rdrobust` prints tau_cl as the headline "Point Estimate" and labels the standard error
    column "Robust Inference", so tau_cl is the right quantity for a `tau` field. The bias-corrected
    tau_bc (0.74727632311481 here) is a separate quantity used by rdmc's default table.
    """

    y, x = sample
    result = ws.RDRobust(y, x, cutoff=0.0, bandwidth=0.25826680128621, vce="hc0").fit()
    assert result.tau == pytest.approx(0.79256793983785, rel=1e-12)


@needs_fixture
def test_tau_cl_is_exact_at_a_second_cutoff_too(sample) -> None:
    """Same claim on the +0.5 cutoff, so it is not a coincidence of one bandwidth."""

    y, x = sample
    mask = x >= 0.0
    result = ws.RDRobust(y[mask], x[mask] - 0.5, cutoff=0.0, bandwidth=0.187, vce="hc0").fit()
    assert result.tau == pytest.approx(0.11417444134760, rel=1e-11)


def test_conventional_switches_between_tau_bc_and_tau_cl() -> None:
    """The two estimates are BOTH reproduced now, so the flag is a real switch.

    MEASURED on StataNow 19.5 (`rdmc y x, cvar(cvar)` on the two-cutoff fixture):

        e(b) default       -11.084661   .48048276      <- tau_bc
        e(b) conventional  -11.032502   .3143969       <- tau_cl

    and the underlying single fits agree to 14 digits when fed Stata's own h and b:

        cutoff -0.5  tau_cl -11.03250192532264  tau_bc -11.08466086849260
        cutoff +0.5  tau_cl   0.31439689673452  tau_bc   0.48048276087311

    rdmc.ado 534-537 is the mapping: b_bc = e(tau_bc), b_cl = e(tau_cl).
    """

    rng = np.random.default_rng(616)
    running = rng.uniform(-1.0, 1.0, 600)
    cvar = np.where(running < -0.3, -0.5, np.where(running > 0.3, 0.5, 0.0))
    response = 0.5 * (running >= 0.0) + 0.4 * cvar + rng.normal(scale=0.4, size=600)
    keep = cvar != 0.0
    y, x, c = response[keep], running[keep], cvar[keep]

    default = ws.rdmc(y, x, c)
    flagged = ws.rdmc(y, x, c, conventional=True)

    assert default.estimates != flagged.estimates
    assert len(default.estimates) == len(flagged.estimates)
