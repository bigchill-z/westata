"""Pin the weight-support inventory as a test, so the count cannot drift silently.

The counts came from PROBING behaviour, not from reading signatures — a signature scan said 35 because
it missed IV2SLS/IVGMM/IVLIML, which accept `weights=` without naming it, and counted aliases twice
(Regress/OLS, Truncreg/TruncatedRegress, Intreg/IntervalRegress, Etregress/EndogenousTreatmentRegress).

There is no remaining weight work: every class now either accepts a weight option or rejects one that
Stata itself rejects. The second bucket is therefore called REFUSES_BY_DESIGN rather than UNSUPPORTED,
because "unsupported" reads as "a feature we have not built yet", and these are not. Section 13.47 of the
audit records the measurement behind each refusal: five commands reject all four weight types outright
(`prais`, `var`, `rreg`, `sqreg`, `bsqreg`), two panel commands reject all four (`xtabond`, `xtunitroot`,
`xtreg re`), and two are composite commands that pass weights through to the inner estimation command
rather than parsing them (`jackknife`, `permute`) — which is why they appear to "accept" four types while
`bootstrap` blocks weights at every position.

This test freezes the CURRENT state. It is deliberately a snapshot, not an aspiration: when a class gains
or loses weight support, the sets here and audit section 13.47 must be updated TOGETHER. A silent drift
would make the audit's "remaining work" list wrong, which is worse than having no list.
"""

import inspect
import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import pytest

import westata as ws

#: Classes that accept a weight option today (deduplicated by class object).
SUPPORTED = {
    # rdbwselect takes weights in Stata (weights() option), and the class form forwards them
    "RDBWSelect",
    "Areg",
    "BetweenOLS",
    "DIDRegress",
    "Eivreg",
    "EndogenousTreatmentRegress",
    "FEOLS",
    "FirstDifferenceOLS",
    "Frontier",
    "Heckman",
    "IV2SLS",
    "IVGMM",
    "IVLIML",
    "IntervalRegress",
    "Logit",
    "Manova",
    "MultinomialLogit",
    "MultivariateRegress",
    "NegativeBinomial",
    "NegativeBinomialNB1",
    "Newey",
    "Nl",
    "OLS",
    "OrderedLogit",
    "OrderedProbit",
    "PanelOLS",
    "PanelLogit",
    "PanelNbRegress",
    "PanelPcse",
    "PanelDIDRegress",
    "PanelGls",
    "PanelPoisson",
    "PanelRegressMLE",
    "PanelRegressPA",
    "PanelProbit",
    "PanelTobit",
    "Poisson",
    "Probit",
    "QuantileRegress",
    "SeeminglyUnrelatedRegress",
    "Tobit",
    "TruncatedNegativeBinomial",
    "TruncatedPoisson",
    "TruncatedRegress",
    "ZeroInflatedNegativeBinomial",
    "ZeroInflatedPoisson",
}

#: Classes that reject weights because Stata rejects them too -- NOT remaining work.
#:
#: Each entry was measured, not assumed. Section 13.47 of the audit records the command and the rcode:
#:
#:   Prais                           prais y x [fw|aw|iw|pw]        -> r(101) for all four
#:   VAR                             var y, lags(1) [W]             -> r(101) for all four
#:   RobustRegress                   rreg y x [W]                   -> r(101) for all four
#:   SimultaneousQuantileRegress      sqreg y x x2 [W], q(.5)        -> r(101) for all four
#:   BootstrappedQuantileRegress      bsqreg y x x2 [W], q(.5)       -> r(101) for all four
#:   PanelAbond                      xtabond y x [W]                -> r(101) for all four
#:   PanelUnitroot                   xtunitroot llc y [W]           -> r(101) for all four
#:   PanelRegressRE                  xtreg y x [W], re              -> r(101) for all four
#:   PanelIVRegress                  xtivreg ... [W]                -> r(101) for all four
#:   Bootstrap                       bootstrap r(mean): ... [W]     -> r(101) outer AND inner
#:
#: `Jackknife` and `Permute` are different: they carry no weight of their own and forward the prefix to
#: the inner command, so `jackknife _b: regress y x [fw=w]` works while the same weights on `ttest` are
#: r(101), and `permute` only accepts them before its own comma. Recording them here would claim a
#: capability the class does not implement; the estimator they wrap (`OLS`) is already in SUPPORTED.
REFUSES_BY_DESIGN = {
    # Stata's rddensity/rdplot/rdmulti have no weight option: rddensity works on the running
    # variable's empirical CDF, where a sampling weight would change what the density means
    "RDPlot",
    "RDDensity",
    "RDMC",
    "RDMCPlot",
    "RDMS",
    "Bootstrap",
    "BootstrappedQuantileRegress",
    "PanelAbond",
    "PanelIVRegress",
    "PanelRegressRE",
    "PanelUnitroot",
    "Prais",
    "RobustRegress",
    "SimultaneousQuantileRegress",
    "VAR",
    # `xtunitroot breitung/fisher/hadri/ht` and `gnbreg` carry no weight option; MEASURED on
    # StataNow 19.5, `xtunitroot fisher|hadri|ht y [fw=w]` all raise r(101) "weights not allowed".
    "Breitung",
    "Fisher",
    "Hadri",
    "HarrisTzavalis",
    "GeneralizedNegBinRegress",
}

#: Composite commands whose weight prefix belongs to the inner estimator, never to themselves.
#: They intercept nothing, so "does class X accept weights" is not a question about class X at all.
PASSES_WEIGHTS_THROUGH = {"Jackknife", "Permute"}

#: Classes needing extra arguments before weights can be probed at all.
UNPROBEABLE = {"AIPW", "IPW", "NearestNeighbourMatching", "RegressionAdjustment"}


def _unique_classes() -> dict[int, str]:
    seen: dict[int, str] = {}
    for name in sorted(dir(ws)):
        obj = getattr(ws, name)
        if not (isinstance(obj, type) and hasattr(obj, "from_formula")):
            continue
        if id(obj) in seen:
            continue
        seen[id(obj)] = name
    return seen


def test_the_inventory_partitions_every_class() -> None:
    """Every from_formula class must appear in exactly one bucket -- no silent omissions."""

    every = set(_unique_classes().values())
    buckets = {
        "SUPPORTED": SUPPORTED,
        "REFUSES_BY_DESIGN": REFUSES_BY_DESIGN,
        "PASSES_WEIGHTS_THROUGH": PASSES_WEIGHTS_THROUGH,
        "UNPROBEABLE": UNPROBEABLE,
    }
    known: set[str] = set()
    for label, bucket in buckets.items():
        overlap = known & bucket
        assert not overlap, f"{label} repeats {sorted(overlap)} from an earlier bucket"
        known |= bucket

    missing = every - known
    extra = known - every
    assert not missing, f"classes with no recorded weight status: {sorted(missing)}"
    assert not extra, f"recorded classes that no longer exist: {sorted(extra)}"


def test_no_class_is_still_listed_as_remaining_work() -> None:
    """The audit's "remaining work" list must be empty: every gap has been closed or explained.

    This is the assertion that would have caught the original problem this inventory exists for -- an
    audit whose "what is left" section drifts out of step with the code. If a future round deliberately
    defers a class, it must add a bucket here with a measured reason, not reuse this one.
    """

    assert not REFUSES_BY_DESIGN & SUPPORTED
    assert not PASSES_WEIGHTS_THROUGH & SUPPORTED
    assert len(SUPPORTED) == 46, (
        "the supported count changed; update the number here and audit section 13.47 together"
    )
    assert len(REFUSES_BY_DESIGN) == 20
    assert len(PASSES_WEIGHTS_THROUGH) == 2


def test_aliases_are_not_double_counted() -> None:
    """`OLS`/`Regress` are the same class object; the inventory must not count both."""

    names = _unique_classes()
    ols_entries = [name for name in names.values() if getattr(ws, name) is ws.OLS]
    assert len(ols_entries) == 1, ols_entries


@pytest.mark.parametrize("name", sorted(SUPPORTED)[:6])
def test_supported_classes_name_a_weight_parameter(name) -> None:
    """Spot-check that the recorded support is real, not just recorded."""

    signature = inspect.signature(getattr(ws, name).from_formula)
    present = {
        key
        for key in ("weights", "freq_weights", "pweight")
        if key in signature.parameters
    }
    assert present, f"{name} is recorded as supported but names no weight parameter"


def test_iv_classes_accept_weights_without_naming_it() -> None:
    """The signature-scan blind spot that made the first inventory count wrong.

    IV2SLS accepts `weights=` (its error says "weights were supplied without weight_type") without listing
    it as a named parameter, so a signature-only map concludes it has no support.
    """

    frame = pd.DataFrame({"y": [1.0, 2.0, 3.0, 4.0], "x": [1.0, 2.0, 4.0, 8.0]})
    for name in ("IV2SLS", "IVGMM", "IVLIML"):
        with pytest.raises(Exception) as caught:
            getattr(ws, name).from_formula("y ~ x", frame, weights="w", weight_type="pweight")
        assert "unexpected keyword" not in str(caught.value), name


def test_the_general_channel_is_wired_for_all_three_types() -> None:
    """`OLS` must match Stata's se(mpg) for each weight type -- and must not alias them.

    MEASURED on auto.dta (74 rows, w cycles 1..5 so sum(w) = 220), `regress price mpg [<type>=w]`:

        fweight  e(V) diag 1125.9986 / 540612.42   e(df_r) 218   -> se(mpg) 33.5559
        aweight  e(V) diag 3409.2737 / 1636854.3   e(df_r)  72   -> se(mpg) 58.3890
        pweight  e(V) diag 3243.1816 / 1937514.2   vce=robust    -> se(mpg) 56.9489

    TWO THINGS THIS PINS, both of which were wrong at some point in this project's history:

    1. fweight's covariance uses the EXPANDED degrees of freedom (218), i.e. fweight really is row
       expansion. An earlier round briefly "fixed" this to the row df (72) and broke
       tests/test_fweight_expansion.py, which was right all along.

    2. pweight IMPLIES a robust VCE (HC1 for regress). Requesting cov_type="nonrobust" explicitly on a
       pweight fit bypasses that and yields the OLS answer -- which is how I first misdiagnosed this as a
       covariance-ordering bug.
    """

    frame = pd.read_csv(r"docs\data\auto.csv")
    frame["w"] = ((frame.index % 5) + 1).astype(float)

    expected = {"fweight": 33.5559, "aweight": 58.3890, "pweight": 56.9489}
    errors = {}
    for weight_type, target in expected.items():
        fitted = ws.OLS.from_formula(
            "price ~ mpg", frame, weights="w", weight_type=weight_type
        ).fit()
        names = [str(n) for n in fitted.param_names]
        errors[weight_type] = float(
            np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))[names.index("mpg")]
        )
        assert errors[weight_type] == pytest.approx(target, rel=1e-5), weight_type

    # fweight and aweight happen to coincide on THIS data only through the _cons entry; se(mpg) differs.
    assert errors["fweight"] != pytest.approx(errors["aweight"], rel=1e-3)
    assert errors["pweight"] != pytest.approx(errors["fweight"], rel=1e-3)
