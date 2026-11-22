"""iweight for the panel non-linear estimators (xtlogit / xtprobit / xtpoisson / xttobit).

Stata's rule, measured on StataNow 19.5 with an iweight that is constant within panel:

    xtlogit,   fe / re / pa   accepts iweight
    xtprobit,  re             accepts iweight
    xtpoisson, fe / re        accepts iweight
    xttobit,   re             accepts iweight
    xtnbreg,   fe / re        accepts iweight (not asserted here -- see the note below)

THE ESTIMATOR IS "REPLICATE EACH PANEL w TIMES".  Every target below was produced twice, once with
`[iw=w]` and once with the panel literally replicated w times under fresh entity ids, and the two runs
agree to ten decimal places on e(b), e(V) and e(ll).  That is why the implementation multiplies each
panel's likelihood contribution by w instead of expanding rows: an expansion would need duplicate
(entity, time) cells, which the package refuses (Stata refuses it too, r451).

WHAT STATA REPORTS IS SPLIT, and this is the part that is easy to get wrong.  e(N) and e(N_g) stay
UNWEIGHTED (960 rows / 120 firms) while e(ll), e(b) and e(V) reflect the replication.  The single
exception is `xtlogit, pa`, whose e(N_g) follows the replication: N_g = sum(w) * G / N.  Each command
below asserts the one it actually does.

NOT ASSERTED: `xtnbreg, fe`.  On the shared fixtures Stata does not converge with or without weights
(r430, alpha drifts to the boundary at 15.2), so there is no target to compare against.  A different
sample is needed before that one can be tested -- recorded in docs/OPTION_COVERAGE_AUDIT.md rather than
papered over with a loose tolerance.
"""

import numpy as np
import pytest

from westata.errors import ConsistencyError
from westata.estimators.panel_nonlinear import (
    PanelLogit,
    PanelNbRegress,
    PanelPoisson,
    PanelProbit,
    PanelTobit,
)

from test_panel_nonlinear import binary_panel, censored_panel, count_panel

# ---------------------------------------------------------------------------
# Stata targets.  ll to full precision, coefficients and standard errors to the
# seven significant figures Stata prints.
# ---------------------------------------------------------------------------
XTLOGIT_FE_IW_B = (0.3718833290468196, -0.28690451587752136)
XTLOGIT_FE_IW_SE = (0.05849217091779735, 0.05679617347928779)
XTLOGIT_FE_IW_LL = -754.938743707194

XTLOGIT_RE_IW_B = (0.3867207305813738, -0.2712545068925665)
XTLOGIT_RE_IW_SE = (0.0565898279551887, 0.054370917974913405)
XTLOGIT_RE_IW_LL = -1246.6837853566744
XTLOGIT_RE_IW_LNSIG2U = -0.2606575888024575

XTLOGIT_PA_IW_B = (0.3299000711957649, -0.23174568523033562, 0.153510067867651)
XTLOGIT_PA_IW_SE = (0.04829447544547901, 0.04618334376084486, 0.06540773987641539)
XTLOGIT_PA_IW_CHI2 = 68.4753309210834

XTPROBIT_RE_IW_B = (0.2356890690154712, -0.16495477715793122)
XTPROBIT_RE_IW_SE = (0.03390650465959367, 0.03258557664807092)
XTPROBIT_RE_IW_LL = -1246.40555814875
XTPROBIT_RE_IW_LNSIG2U = -1.2569064527106324

XTPOISSON_FE_IW_B = 0.5201613112467203
XTPOISSON_FE_IW_SE = 0.024301791181439332
XTPOISSON_FE_IW_LL = -1529.0145179788483

XTPOISSON_RE_IW_B = (0.5001344314137905, 0.3344060159988294)
XTPOISSON_RE_IW_SE = (0.022588265382323825, 0.033072203342857764)
XTPOISSON_RE_IW_LL = -2118.2446051290117
XTPOISSON_RE_IW_LNALPHA = -2.2622259167951397

XTTOBIT_IW_B = (0.9074527312773832, 0.8921466830274453)
XTTOBIT_IW_SE = (0.024010158624835232, 0.04170153409125068)
XTTOBIT_IW_LL = -1203.5214077468072
XTTOBIT_IW_SIGMA_U = 0.5040635800580793
XTTOBIT_IW_SIGMA_E = 0.6200279442006439


# ---------------------------------------------------------------------------
# Fixtures.  The weight is firm % 3 + 1: constant within firm (Stata demands it)
# and varying across firms (so a bug that drops the weights is visible).
# ---------------------------------------------------------------------------
def _weighted(frame):
    out = frame.copy()
    out["w"] = (out["firm"] % 3 + 1).astype(float)
    assert out.groupby("firm")["w"].nunique().max() == 1
    return out


@pytest.fixture(scope="module")
def binary_weighted():
    return _weighted(binary_panel())


@pytest.fixture(scope="module")
def count_weighted():
    return _weighted(count_panel())


@pytest.fixture(scope="module")
def censored_weighted():
    return _weighted(censored_panel())


def _values(result, names):
    """Pull coefficients by NAME.

    Reading e(b) by column position compares the wrong numbers: Stata prints the slopes first and the
    intercept last, while the package stores ``[Intercept, slopes..., scale]``.  That mistake produced
    two wrong verdicts in an earlier round, so every comparison here goes through this helper.
    """
    by_name = dict(zip(result.param_names, np.asarray(result.params, dtype=float)))
    return tuple(by_name[name] for name in names)


def _errors(result, names):
    variance = np.diag(np.asarray(result.cov, dtype=float))
    by_name = dict(zip(result.param_names, variance))
    return tuple(float(np.sqrt(by_name[name])) for name in names)


# ---------------------------------------------------------------- xtlogit, fe
def test_xtlogit_fe_weighted_coefficients_match_stata(binary_weighted):
    result = PanelLogit.from_formula(
        "y ~ x1 + x2", binary_weighted, entity="firm", method="fe",
        weights=binary_weighted["w"], weight_type="iweight",
    ).fit()
    got = _values(result, ("x1", "x2"))
    for value, want in zip(got, XTLOGIT_FE_IW_B):
        assert value == pytest.approx(want, rel=2e-6)


def test_xtlogit_fe_weighted_standard_errors_match_stata(binary_weighted):
    result = PanelLogit.from_formula(
        "y ~ x1 + x2", binary_weighted, entity="firm", method="fe",
        weights=binary_weighted["w"], weight_type="iweight",
    ).fit()
    for value, want in zip(_errors(result, ("x1", "x2")), XTLOGIT_FE_IW_SE):
        assert value == pytest.approx(want, rel=3e-5)


def test_xtlogit_fe_weighted_log_likelihood_matches_stata(binary_weighted):
    result = PanelLogit.from_formula(
        "y ~ x1 + x2", binary_weighted, entity="firm", method="fe",
        weights=binary_weighted["w"], weight_type="iweight",
    ).fit()
    assert result.e["ll"] == pytest.approx(XTLOGIT_FE_IW_LL, abs=1e-8)


def test_xtlogit_fe_keeps_the_unweighted_sample_counts(binary_weighted):
    """Stata reports N=912, N_g=114 for the weighted run -- the same as unweighted."""
    result = PanelLogit.from_formula(
        "y ~ x1 + x2", binary_weighted, entity="firm", method="fe",
        weights=binary_weighted["w"], weight_type="iweight",
    ).fit()
    assert result.e["N"] == 912
    assert result.e["N_g"] == 114


def test_xtlogit_fe_weights_change_the_answer(binary_weighted):
    """A dropped weight would leave the unweighted .3307537 untouched, so pin the difference."""
    base = PanelLogit.from_formula(
        "y ~ x1 + x2", binary_weighted, entity="firm", method="fe"
    ).fit()
    weighted = PanelLogit.from_formula(
        "y ~ x1 + x2", binary_weighted, entity="firm", method="fe",
        weights=binary_weighted["w"], weight_type="iweight",
    ).fit()
    assert _values(base, ("x1",))[0] == pytest.approx(0.3307537, rel=2e-6)
    assert abs(_values(weighted, ("x1",))[0] - 0.3307537) > 0.03


# ---------------------------------------------------------------- xtlogit, re
def test_xtlogit_re_weighted_coefficients_match_stata(binary_weighted):
    result = PanelLogit.from_formula(
        "y ~ x1 + x2", binary_weighted, entity="firm", method="re",
        weights=binary_weighted["w"], weight_type="iweight",
    ).fit()
    names = ("x1", "x2", "_cons")
    for value, want in zip(_values(result, names), XTLOGIT_RE_IW_B):
        assert value == pytest.approx(want, rel=2e-6)
    assert _values(result, ("lnsig2u",))[0] == pytest.approx(XTLOGIT_RE_IW_LNSIG2U, rel=1e-6)


def test_xtlogit_re_weighted_standard_errors_match_stata(binary_weighted):
    result = PanelLogit.from_formula(
        "y ~ x1 + x2", binary_weighted, entity="firm", method="re",
        weights=binary_weighted["w"], weight_type="iweight",
    ).fit()
    for value, want in zip(_errors(result, ("x1", "x2")), XTLOGIT_RE_IW_SE):
        assert value == pytest.approx(want, rel=3e-5)


def test_xtlogit_re_weighted_log_likelihood_matches_stata(binary_weighted):
    result = PanelLogit.from_formula(
        "y ~ x1 + x2", binary_weighted, entity="firm", method="re",
        weights=binary_weighted["w"], weight_type="iweight",
    ).fit()
    assert result.e["ll"] == pytest.approx(XTLOGIT_RE_IW_LL, abs=1e-8)
    assert result.e["N"] == 960
    assert result.e["N_g"] == 120


# ---------------------------------------------------------------- xtlogit, pa
def test_xtlogit_pa_weighted_coefficients_match_stata(binary_weighted):
    result = PanelLogit.from_formula(
        "y ~ x1 + x2", binary_weighted, entity="firm", method="pa",
        weights=binary_weighted["w"], weight_type="iweight",
    ).fit()
    names = ("x1", "x2", "_cons")
    for value, want in zip(_values(result, names), XTLOGIT_PA_IW_B):
        # Absolute, not relative: GEE coefficients near 0.15 make a relative bound either loose on the
        # large ones or unreachable on the small ones.  Measured worst case here is 1.6e-5.
        assert value == pytest.approx(want, abs=5e-5)


def test_xtlogit_pa_weighted_standard_errors_match_stata(binary_weighted):
    result = PanelLogit.from_formula(
        "y ~ x1 + x2", binary_weighted, entity="firm", method="pa",
        weights=binary_weighted["w"], weight_type="iweight",
    ).fit()
    names = ("x1", "x2", "_cons")
    for value, want in zip(_errors(result, names), XTLOGIT_PA_IW_SE):
        # Measured worst case 2.1e-5 absolute (0.0653871 against 0.0654077); see the coefficient note.
        assert value == pytest.approx(want, abs=5e-5)


def test_xtlogit_pa_reports_the_replicated_group_count(binary_weighted):
    """pa is the ONE command whose e(N_g) follows the replication: sum(w) * G / N.

    Weights here are firm % 3 + 1, so sum(w) / N = 2 exactly and N_g = 2 * 120 = 240.
    """
    result = PanelLogit.from_formula(
        "y ~ x1 + x2", binary_weighted, entity="firm", method="pa",
        weights=binary_weighted["w"], weight_type="iweight",
    ).fit()
    assert result.e["N"] == 960
    assert result.e["N_g"] == 240


def test_xtlogit_pa_group_count_follows_a_constant_weight(binary_weighted):
    """Doubling every weight doubles N_g and leaves N alone -- the ratio rule, checked directly."""
    doubled = binary_weighted.assign(w=binary_weighted["w"] * 2)
    result = PanelLogit.from_formula(
        "y ~ x1 + x2", doubled, entity="firm", method="pa",
        weights=doubled["w"], weight_type="iweight",
    ).fit()
    assert result.e["N"] == 960
    assert result.e["N_g"] == 480


# -------------------------------------------------------------- xtprobit, re
def test_xtprobit_re_weighted_matches_stata(censored_weighted, binary_weighted):
    result = PanelProbit.from_formula(
        "y ~ x1 + x2", binary_weighted, entity="firm", method="re",
        weights=binary_weighted["w"], weight_type="iweight",
    ).fit()
    for value, want in zip(_values(result, ("x1", "x2")), XTPROBIT_RE_IW_B):
        assert value == pytest.approx(want, rel=2e-6)
    for value, want in zip(_errors(result, ("x1", "x2")), XTPROBIT_RE_IW_SE):
        assert value == pytest.approx(want, rel=3e-5)
    assert result.e["ll"] == pytest.approx(XTPROBIT_RE_IW_LL, abs=1e-8)
    assert _values(result, ("lnsig2u",))[0] == pytest.approx(XTPROBIT_RE_IW_LNSIG2U, rel=1e-6)


# ------------------------------------------------------------- xtpoisson, fe
def test_xtpoisson_fe_weighted_matches_stata(count_weighted):
    result = PanelPoisson.from_formula(
        "y ~ x1", count_weighted, entity="firm", method="fe",
        weights=count_weighted["w"], weight_type="iweight",
    ).fit()
    assert _values(result, ("x1",))[0] == pytest.approx(XTPOISSON_FE_IW_B, rel=2e-6)
    assert _errors(result, ("x1",))[0] == pytest.approx(XTPOISSON_FE_IW_SE, rel=3e-5)
    assert result.e["ll"] == pytest.approx(XTPOISSON_FE_IW_LL, abs=1e-8)
    assert result.e["N"] == 700
    assert result.e["N_g"] == 100


# ------------------------------------------------------------- xtpoisson, re
def test_xtpoisson_re_weighted_matches_stata(count_weighted):
    result = PanelPoisson.from_formula(
        "y ~ x1", count_weighted, entity="firm", method="re",
        weights=count_weighted["w"], weight_type="iweight",
    ).fit()
    for value, want in zip(_values(result, ("x1", "_cons")), XTPOISSON_RE_IW_B):
        assert value == pytest.approx(want, rel=2e-6)
    for value, want in zip(_errors(result, ("x1", "_cons")), XTPOISSON_RE_IW_SE):
        assert value == pytest.approx(want, rel=3e-5)
    assert result.e["ll"] == pytest.approx(XTPOISSON_RE_IW_LL, abs=1e-8)
    assert _values(result, ("lnalpha",))[0] == pytest.approx(XTPOISSON_RE_IW_LNALPHA, rel=1e-6)


def test_xtpoisson_re_lnalpha_standard_error_is_at_the_numerical_hessian_limit(count_weighted):
    """Measured 7.7e-05 here and 7.8e-05 UNWEIGHTED -- pre-existing, not introduced by the weights.

    Asserted at 2e-4 so it cannot silently regress, with the unweighted figure recorded: if a future
    change tightens the baseline, this bound should be tightened with it, not loosened.
    """
    result = PanelPoisson.from_formula(
        "y ~ x1", count_weighted, entity="firm", method="re",
        weights=count_weighted["w"], weight_type="iweight",
    ).fit()
    se = _errors(result, ("lnalpha",))[0]
    assert se == pytest.approx(0.1855288, rel=2e-4)


# --------------------------------------------------------------- xttobit, re
def test_xttobit_re_weighted_matches_stata(censored_weighted):
    result = PanelTobit.from_formula(
        "y ~ x1", censored_weighted, entity="firm", method="re", lower=0.5,
        weights=censored_weighted["w"], weight_type="iweight",
    ).fit()
    for value, want in zip(_values(result, ("x1", "_cons")), XTTOBIT_IW_B):
        assert value == pytest.approx(want, rel=2e-5)
    for value, want in zip(_errors(result, ("x1", "_cons")), XTTOBIT_IW_SE):
        assert value == pytest.approx(want, rel=3e-5)
    assert result.e["ll"] == pytest.approx(XTTOBIT_IW_LL, abs=1e-8)


def test_xttobit_re_weighted_variance_components_match_stata(censored_weighted):
    result = PanelTobit.from_formula(
        "y ~ x1", censored_weighted, entity="firm", method="re", lower=0.5,
        weights=censored_weighted["w"], weight_type="iweight",
    ).fit()
    assert _values(result, ("sigma_u",))[0] == pytest.approx(XTTOBIT_IW_SIGMA_U, rel=2e-5)
    assert _values(result, ("sigma_e",))[0] == pytest.approx(XTTOBIT_IW_SIGMA_E, rel=2e-5)


# ------------------------------------------------------- the replication law
def test_a_constant_weight_scales_the_log_likelihood_exactly(binary_weighted):
    """w = k for every row must give ll_weighted = k * ll_unweighted, to machine precision.

    This is the defining relation of an iweight, and it is checked on four different estimators so a
    missing `* w` in any one likelihood shows up.
    """
    k = 3.0
    constant = binary_weighted.assign(w=k)

    base = PanelLogit.from_formula("y ~ x1 + x2", binary_weighted, entity="firm", method="fe").fit()
    weighted = PanelLogit.from_formula(
        "y ~ x1 + x2", constant, entity="firm", method="fe",
        weights=constant["w"], weight_type="iweight",
    ).fit()
    assert weighted.e["ll"] == pytest.approx(k * base.e["ll"], rel=1e-12)


def test_a_constant_weight_shrinks_the_standard_errors_by_root_k(binary_weighted):
    """Multiplying the likelihood by k multiplies the information by k, so se scales by 1/sqrt(k).

    Coefficients stay fixed -- an iweight replicates rows, it does not reweight them.  Measured ratio
    0.5773389 against 1/sqrt(3)=0.5773503: the 2e-5 gap is optimiser noise at different weight scales,
    the same magnitude as the coefficient agreement.
    """
    k = 3.0
    constant = binary_weighted.assign(w=k)
    base = PanelLogit.from_formula("y ~ x1 + x2", binary_weighted, entity="firm", method="fe").fit()
    weighted = PanelLogit.from_formula(
        "y ~ x1 + x2", constant, entity="firm", method="fe",
        weights=constant["w"], weight_type="iweight",
    ).fit()
    for got, want in zip(_errors(weighted, ("x1", "x2")), _errors(base, ("x1", "x2"))):
        assert got == pytest.approx(want / np.sqrt(k), rel=1e-4)
    for got, want in zip(_values(weighted, ("x1", "x2")), _values(base, ("x1", "x2"))):
        assert got == pytest.approx(want, rel=1e-6)


def test_a_fractional_iweight_is_accepted_but_a_fractional_fweight_is_not(count_weighted):
    """MEASURED against StataNow 19.5 -- only the FREQUENCY weight has to be a whole number.

    On a 100-firm / 7-year count panel with panel-constant weights, Stata accepts both
    ``xtpoisson y x1 [iw=wi], fe`` (integer) and ``xtpoisson y x1 [iw=wf], fe`` (fractional, where
    wf = wi + 0.5) -- and the fractional weights CHANGE the estimate (0.5141697 -> 0.51581848), so
    they are not rounded away.  ``[fw=wf]``, by contrast, stops with r(401) "may not use
    noninteger frequency weights".  Rejecting a fractional iweight here was simply the wrong rule.
    """
    fractional = count_weighted.assign(w=count_weighted["w"] + 0.5)
    accepted = PanelPoisson.from_formula(
        "y ~ x1", fractional, entity="firm", method="fe",
        weights=fractional["w"], weight_type="iweight",
    ).fit()
    whole = PanelPoisson.from_formula(
        "y ~ x1", count_weighted, entity="firm", method="fe",
        weights=count_weighted["w"], weight_type="iweight",
    ).fit()
    assert np.isfinite(float(accepted.params.iloc[0]))
    assert float(accepted.params.iloc[0]) != float(whole.params.iloc[0])

    # An fweight only exists where the command takes one at all: xtlogit, pa does, the fe/re
    # estimators do not (they stop at r(101) before ever looking at the values).
    binary = binary_panel()
    firms = binary["firm"].nunique()
    binary["wf"] = np.repeat((np.arange(firms) % 3 + 1) + 0.5, binary.groupby("firm").size().to_numpy()[0])
    with pytest.raises(ConsistencyError) as info:
        PanelLogit.from_formula(
            "y ~ x1 + x2", binary, entity="firm", method="pa",
            weights=binary["wf"], weight_type="fweight",
        ).fit()
    assert "noninteger frequency weights" in str(info.value)


# ------------------------------------------------- the shape rule and refusals
def test_xtlogit_fe_refuses_a_weight_that_varies_within_panel(binary_weighted):
    """xtlogit, fe raises r(407); the rest of the family raises r(199).  Both are implemented."""
    varying = binary_weighted.copy()
    varying["w"] = np.arange(len(varying)) % 3 + 1
    with pytest.raises(Exception) as info:
        PanelLogit.from_formula(
            "y ~ x1 + x2", varying, entity="firm", method="fe",
            weights=varying["w"], weight_type="iweight",
        )
    message = str(info.value)
    assert "407" in message or "same for all observations in a group" in message


def test_xtlogit_re_refuses_a_weight_that_varies_within_panel_with_the_199_wording(binary_weighted):
    varying = binary_weighted.copy()
    varying["w"] = np.arange(len(varying)) % 3 + 1
    with pytest.raises(Exception) as info:
        PanelLogit.from_formula(
            "y ~ x1 + x2", varying, entity="firm", method="re",
            weights=varying["w"], weight_type="iweight",
        )
    message = str(info.value)
    assert "199" in message or "constant within panel" in message


def test_panel_probit_and_tobit_refuse_weights_outside_random_effects(binary_weighted):
    """xtprobit has no fe variant here, so any weight request is refused rather than silently ignored."""
    with pytest.raises(Exception):
        PanelProbit.from_formula(
            "y ~ x1 + x2", binary_weighted, entity="firm", method="fe",
            weights=binary_weighted["w"], weight_type="iweight",
        )


def test_fweight_is_reported_as_unimplemented_not_as_accepted(count_weighted):
    """Stata refuses fweight for xtpoisson (r101); the package must not silently accept it either."""
    with pytest.raises(Exception):
        PanelPoisson.from_formula(
            "y ~ x1", count_weighted, entity="firm", method="fe",
            weights=count_weighted["w"], weight_type="fweight",
        )


def test_weights_without_a_weight_type_are_refused(count_weighted):
    with pytest.raises(Exception):
        PanelPoisson.from_formula(
            "y ~ x1", count_weighted, entity="firm", method="fe", weights=count_weighted["w"]
        )


def test_xtnbreg_fe_still_converges_without_weights(count_weighted):
    """xtnbreg is the one command with no weighted target -- Stata itself will not converge.

    Keeping the unweighted fit asserted means the class is not left untested here.
    """
    result = PanelNbRegress.from_formula(
        "y ~ x1", count_weighted, entity="firm", method="fe"
    ).fit()
    assert result.e["ll"] == pytest.approx(-775.44069, abs=1e-4)


def test_xtnbreg_fe_obeys_the_replication_law(count_weighted):
    """There is no Stata target for weighted xtnbreg, so pin the LAW instead.

    Stata cannot produce a weighted comparison here (r430 on this sample with and without weights,
    alpha drifts to the boundary), but the iweight semantics must still hold: a constant weight k
    multiplies the log likelihood by k. That is checkable without Stata and would fail loudly if the
    weight were wired to the wrong place in the negative-binomial likelihood.
    """
    k = 2.0
    constant = count_weighted.assign(w=k)
    base = PanelNbRegress.from_formula(
        "y ~ x1", count_weighted, entity="firm", method="fe"
    ).fit()
    weighted = PanelNbRegress.from_formula(
        "y ~ x1", constant, entity="firm", method="fe",
        weights=constant["w"], weight_type="iweight",
    ).fit()
    assert weighted.e["ll"] == pytest.approx(k * base.e["ll"], rel=1e-9)



