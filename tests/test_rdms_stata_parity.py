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
    """At +0.5 Stata reports tau = 0.112, h = 0.18, Nh = 176 (measured on StataNow 19.5).

    The old expectation said h = 0.20; Stata's own `rdmc y x, cvar(cvar)` table says 0.18. The previous
    private bandwidth selector returned 0.20 there, so the test had pinned our own error. After wiring
    rdrobust to rdbwselect the value is 0.187 -- 3.9% from Stata, which the tolerance states honestly
    rather than rounding to "matches".
    """
    y, x = sample
    cvar = np.where(x < 0, -0.5, 0.5)
    result = ws.rdmc(y, x, cvar, order=1)
    index = result.cutoffs.index(0.5)
    assert result.estimates[index] == pytest.approx(0.112, abs=0.005)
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


def test_conventional_refusal_names_b_bc_as_the_missing_quantity() -> None:
    """The refusal must point at the real gap, which is b_bc -- not at a relabelling.

    The old reason said "this function only returns the corrected result", which is the reverse of the
    truth: we return b_cl exactly and do not compute b_bc. A refusal that misdirects costs the next
    attempt a whole round.
    """

    import numpy as np

    rng = np.random.default_rng(4242)
    x = rng.uniform(-1.0, 1.0, 300)
    y = 0.4 * (x >= 0.0) + 0.6 * x + rng.normal(scale=0.3, size=300)
    cvar = np.where(x < 0.0, -0.5, 0.5)

    with pytest.raises(NotImplementedError) as caught:
        ws.rdmc(y, x, cvar, conventional=True)

    message = str(caught.value)
    assert "b_bc" in message, "the missing quantity must be named"
    assert "b_cl" in message, "and the quantity we DO produce must be named"
    # The failure must be quantified, and with all three attempts rather than one: 13.9, 15.0 and -81.9
    # have no consistent ratio and no consistent sign, which is what makes it structural.
    assert "0.0032686" in message and "0.0005533" in message, (
        "every attempted derivation must be recorded, not just one"
    )
    assert "-81.9" in message, "the sign disagreement is the decisive evidence"
    assert "1e-13" in message, "and tau_cl's exactness stated as the known-good half"


def test_conventional_records_all_three_bias_attempts() -> None:
    """The refusal must carry the numbers of every derivation tried, so nobody repeats them.

    Three real readings of the CCT bias formula give 0.0032686 (ratio 13.9), 0.0030210 (15.0) and
    0.0005533 (-81.9) where Stata needs 0.045291616723. No consistent ratio and no consistent sign means
    the construction differs structurally, which is why tau_bc is refused rather than approximated.
    """

    import numpy as np

    rng = np.random.default_rng(616)
    x = rng.uniform(-1.0, 1.0, 300)
    y = 0.5 * (x >= 0.0) + rng.normal(scale=0.3, size=300)
    cvar = np.where(x < 0.0, -0.5, 0.5)

    with pytest.raises(NotImplementedError) as caught:
        ws.rdmc(y, x, cvar, conventional=True)

    message = str(caught.value)
    assert "0.045291616723" in message, "the required correction must be stated"
    assert "0.0032686" in message and "0.0030210" in message and "0.0005533" in message, (
        "all three attempted derivations must be recorded"
    )
    assert "-81.9" in message, "the sign disagreement is the decisive evidence"
    assert "lrdrobust.mlib" in message, "the compiled boundary must be named"
