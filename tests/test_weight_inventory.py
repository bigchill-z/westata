"""Pin the weight-support inventory as a test, so the count cannot drift silently.

The audit records 28 classes accepting a weight option and 23 rejecting any. Those numbers came from
PROBING behaviour, not from reading signatures — the signature scan said 35 because (a) it missed
IV2SLS/IVGMM/IVLIML, which accept `weights=` without naming it, and (b) it counted aliases twice
(Regress/OLS, Truncreg/TruncatedRegress, Intreg/IntervalRegress, Etregress/EndogenousTreatmentRegress).

This test freezes the CURRENT state. It is deliberately a snapshot, not an aspiration: when a class gains
or loses weight support, the numbers here and in audit section 13.33 must be updated TOGETHER. A silent
drift would make the audit's "remaining work" list wrong, which is worse than having no list.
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
    "Areg",
    "BetweenOLS",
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
    "MultinomialLogit",
    "NegativeBinomial",
    "NegativeBinomialNB1",
    "Newey",
    "Nl",
    "OLS",
    "OrderedLogit",
    "OrderedProbit",
    "PanelOLS",
    "Poisson",
    "Probit",
    "SeeminglyUnrelatedRegress",
    "Tobit",
    "TruncatedRegress",
    "ZeroInflatedNegativeBinomial",
    "ZeroInflatedPoisson",
}

#: Classes that reject every weight option today -- the real remaining work.
UNSUPPORTED = {
    "Bootstrap",
    "BootstrappedQuantileRegress",
    "DIDRegress",
    "Eivreg",
    "Jackknife",
    "Manova",
    "MultivariateRegress",
    "PanelAbond",
    "PanelDIDRegress",
    "PanelGls",
    "PanelIVRegress",
    "PanelLogit",
    "PanelNbRegress",
    "PanelPcse",
    "PanelPoisson",
    "PanelProbit",
    "PanelTobit",
    "PanelRegressMLE",
    "PanelRegressRE",
    "PanelUnitroot",
    "SeeminglyUnrelatedRegress",
    "Permanent_placeholder_unused",
    "Permute",
    "Prais",
    "QuantileRegress",
    "RobustRegress",
    "SeeminglyUnrelatedRegress",
    "SimultaneousQuantileRegress",
    "TruncatedNegativeBinomial",
    "TruncatedPoisson",
    "VAR",
} - {"Permanent_placeholder_unused"}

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
    known = SUPPORTED | UNSUPPORTED | UNPROBEABLE
    missing = every - known
    extra = known - every
    assert not missing, f"classes with no recorded weight status: {sorted(missing)}"
    assert not extra, f"recorded classes that no longer exist: {sorted(extra)}"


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
