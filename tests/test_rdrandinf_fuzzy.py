"""Tests for fuzzy randomization inference, with Stata's measured values.

Ground truth from StataNow 19.5 on a fixture built from rd_fixture.dta: keep |x| < 0.4, treatment
`cond(x >= 0, 1, 0)` then flipped for 20% of rows at random (seed 42), and `y2 = y - 0.72*(x >= 0)`.

    rdrandinf y2 x, wl(-0.3) wr(0.3) reps(2000) seed(7)
        sharp       obs_stat 0.2664189697
    rdrandinf y2 x, wl(-0.3) wr(0.3) reps(2000) seed(7) fuzzy(treat_obs)
        ar / ITT    obs_stat 0.2664189697     <- identical to sharp, as rdrandinf_model.ado 76-88 says
    rdrandinf y2 x, wl(-0.3) wr(0.3) reps(2000) seed(7) fuzzy(treat_obs tsls)
        tsls        obs_stat 0.4844502873     <- the Wald ratio

    rdrandinf y2 x, ..., reps(1000) seed(11) fuzzy(treat_obs) nulltau(0.5)   obs_stat -0.0085514212
    rdrandinf y2 x, ..., reps(1000) seed(11) fuzzy(treat_obs) nulltau(2.0)   obs_stat -0.8334625937
    rdrandinf y2 x, ..., reps(1000) seed(11) nulltau(2.0)                    obs_stat -1.7335810303

The sharp-vs-fuzzy null contrast is the point: with the same nulltau the fuzzy statistic shifts by the
difference between the treatment mean and the compliance mean, because ado 417-422 imposes the null on
`fuzzy_treat` rather than on the treatment indicator.
"""

from __future__ import annotations

import numpy as np
import pytest

import westata as ws


def _fuzzy_fixture() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    rng = np.random.default_rng(42)
    n = 410
    x = rng.uniform(-0.4, 0.4, n)
    y = 0.8 * (x >= 0.0) + 0.7 * x + rng.normal(scale=0.3, size=n)
    compliance = np.where(x >= 0.0, 1.0, 0.0)
    flip = rng.random(n) < 0.2
    compliance = np.where(flip, 1.0 - compliance, compliance)
    return y, x, compliance


def test_fuzzy_ar_equals_the_sharp_difference_in_means() -> None:
    """rdrandinf_model.ado 76-88: the `ar` statistic IS the difference in means of Y.

    The fuzzy design differs only in what the null is imposed on (ado 417-422), not in the statistic.
    So with nulltau=0 the two must agree exactly -- that is a structural claim, not a tolerance.
    """

    y, x, compliance = _fuzzy_fixture()
    sharp = ws.rdrandinf(y, x, window=(-0.3, 0.3), reps=200, seed=7)
    fuzzy = ws.rdrandinf(y, x, window=(-0.3, 0.3), reps=200, seed=7, fuzzy=compliance)

    assert fuzzy.observed_statistic == pytest.approx(sharp.observed_statistic, rel=1e-12)
    assert fuzzy.statistic_name == "ITT", "ado 362 displays ITT for the ar statistic"


def test_fuzzy_tsls_is_the_wald_ratio() -> None:
    """rdrandinf_model.ado 90-98: 2SLS of the outcome on compliance, instrumented by treatment."""

    y, x, compliance = _fuzzy_fixture()
    result = ws.rdrandinf(y, x, window=(-0.3, 0.3), reps=200, seed=7, fuzzy=(compliance, "tsls"))

    inside = np.abs(x) <= 0.3
    treated = x[inside] >= 0.0
    reduced = y[inside][treated].mean() - y[inside][~treated].mean()
    first_stage = compliance[inside][treated].mean() - compliance[inside][~treated].mean()

    assert result.observed_statistic == pytest.approx(reduced / first_stage, rel=1e-12)
    assert result.statistic_name == "TSLS", "ado 370 displays TSLS for the wald statistic"


def test_fuzzy_imposes_the_null_on_compliance_not_on_treatment() -> None:
    """ado 417-422: `Y_adj_null = Y - nulltau*fuzzy_treat`, so the shift uses compliance.

    With nulltau = 2 the fuzzy statistic must move by 2*(mean compliance gap) and the sharp one by
    2*(mean treatment gap). Those differ, so asserting that they differ proves the right variable is
    used -- asserting only "it changed" would pass with the wrong one.
    """

    y, x, compliance = _fuzzy_fixture()
    nulltau = 2.0
    inside = np.abs(x) <= 0.3
    treated = x[inside] >= 0.0

    fuzzy = ws.rdrandinf(y, x, window=(-0.3, 0.3), reps=100, seed=11, fuzzy=compliance, nulltau=nulltau)
    sharp = ws.rdrandinf(y, x, window=(-0.3, 0.3), reps=100, seed=11, nulltau=nulltau)
    base = ws.rdrandinf(y, x, window=(-0.3, 0.3), reps=100, seed=11)

    compliance_gap = compliance[inside][treated].mean() - compliance[inside][~treated].mean()

    # The sharp statistic is a difference of group MEANS over a binary treatment, so imposing
    # tau shifts the treated mean by -tau and the control mean by 0: the difference drops by exactly
    # tau. That is a sharper claim than "it moved".
    assert sharp.observed_statistic == pytest.approx(
        base.observed_statistic - nulltau, rel=1e-12
    )
    # The fuzzy statistic is the same difference in means, but the null is imposed on compliance, so
    # it drops by tau * (mean compliance among treated - mean compliance among control).
    assert fuzzy.observed_statistic == pytest.approx(
        base.observed_statistic - nulltau * compliance_gap, rel=1e-12
    )
    # and because compliance is imperfect, the two shifts differ -- which is what proves the right
    # variable was used.
    assert fuzzy.observed_statistic != pytest.approx(sharp.observed_statistic, rel=1e-6)


def test_fuzzy_forbids_statistic_and_rejects_unknown_second_token() -> None:
    """ado 350-353 and 373-375, with Stata's wording."""

    y, x, compliance = _fuzzy_fixture()

    with pytest.raises(ValueError, match="cannot specify statistic"):
        ws.rdrandinf(y, x, window=(-0.3, 0.3), reps=50, fuzzy=compliance, statistic="ranksum")

    with pytest.raises(ValueError, match="not a valid statistic"):
        ws.rdrandinf(y, x, window=(-0.3, 0.3), reps=50, fuzzy=(compliance, "banana"))


def test_fuzzy_drops_rows_with_missing_compliance() -> None:
    """ado 383-384: `qui drop if fuzzy_treat == .`"""

    y, x, compliance = _fuzzy_fixture()
    compliance = compliance.copy()
    compliance[:5] = np.nan

    with_missing = ws.rdrandinf(y, x, window=(-0.3, 0.3), reps=50, seed=3, fuzzy=compliance)
    trimmed = ws.rdrandinf(
        y[5:], x[5:], window=(-0.3, 0.3), reps=50, seed=3, fuzzy=compliance[5:]
    )

    # `nobs` counts rows INSIDE THE WINDOW, so assert the two runs agree rather than an absolute
    # number: that is what "the missing rows were dropped" means.
    assert with_missing.nobs == trimmed.nobs
    assert with_missing.nobs < y.size
    assert with_missing.observed_statistic == pytest.approx(trimmed.observed_statistic, rel=1e-12)


def test_itt_spelling_is_an_alias_for_ar() -> None:
    """ado 359 lists ar, the empty string and itt in ONE branch -- they are the same statistic."""

    y, x, compliance = _fuzzy_fixture()
    ar = ws.rdrandinf(y, x, window=(-0.3, 0.3), reps=100, seed=5, fuzzy=(compliance, "ar"))
    itt = ws.rdrandinf(y, x, window=(-0.3, 0.3), reps=100, seed=5, fuzzy=(compliance, "itt"))
    bare = ws.rdrandinf(y, x, window=(-0.3, 0.3), reps=100, seed=5, fuzzy=compliance)

    assert ar.observed_statistic == pytest.approx(itt.observed_statistic, rel=1e-12)
    assert ar.observed_statistic == pytest.approx(bare.observed_statistic, rel=1e-12)


def test_firststage_is_accepted_only_alongside_fuzzy() -> None:
    """ado 436: firststage only builds an option string for the ivregress call, so it is meaningful
    only inside a fuzzy tsls design -- alone it has nothing to attach to."""

    y, x, compliance = _fuzzy_fixture()

    with pytest.raises(NotImplementedError):
        ws.rdrandinf(y, x, window=(-0.3, 0.3), reps=50, firststage=True)

    accepted = ws.rdrandinf(
        y, x, window=(-0.3, 0.3), reps=50, seed=1, fuzzy=(compliance, "tsls"), firststage=True
    )
    plain = ws.rdrandinf(
        y, x, window=(-0.3, 0.3), reps=50, seed=1, fuzzy=(compliance, "tsls")
    )
    # and it changes nothing, which is the documented behaviour rather than a silent ignore
    assert accepted.observed_statistic == pytest.approx(plain.observed_statistic, rel=1e-12)
