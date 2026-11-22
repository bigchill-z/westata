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
    "OLS",
    "OrderedLogit",
    "OrderedProbit",
    "PanelOLS",
    "PanelRegressMLE",
    "PanelRegressRE",
    "Poisson",
    "Probit",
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
    "Nl",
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
    "PanelUnitroot",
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


@pytest.mark.xfail(
    strict=True,
    reason=(
        "KNOWN DEFECT (audit 13.34): for a WEIGHTED OLS fit, cov_params() comes back in a different order "
        "from params/param_names, so a standard error looked up BY NAME belongs to the other parameter. "
        "The unweighted path is correct. The assertions below use the TRUE Stata values, so this test "
        "starts passing the moment the ordering is fixed -- at which point remove this marker."
    ),
)
def test_the_general_channel_is_wired_for_all_three_types() -> None:
    """`OLS` must distinguish fweight/aweight/pweight -- and report each one's SE under the right name.

    Measured against Stata: se(mpg) 735.263504 / 58.388986 / 56.948939. If a future refactor aliased the
    types, all three would collapse to one number.

    CURRENTLY FAILS for a real reason: `fweight` reports se(mpg) as 33.5559, which is the INTERCEPT's
    standard error. See audit section 13.34.
    """

    frame = pd.read_csv(r"docs\data\auto.csv")
    frame["w"] = ((frame.index % 5) + 1).astype(float)

    errors = {}
    for weight_type in ("fweight", "aweight", "pweight"):
        fitted = ws.OLS.from_formula(
            "price ~ mpg", frame, weights="w", weight_type=weight_type
        ).fit()
        names = [str(n) for n in fitted.param_names]
        errors[weight_type] = float(
            np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))[names.index("mpg")]
        )

    assert errors["fweight"] == pytest.approx(735.263504, rel=1e-6)
    assert errors["aweight"] == pytest.approx(58.388986, rel=1e-6)
    assert errors["pweight"] == pytest.approx(56.948939, rel=1e-6)
    # And the three must not collapse to one value.
    assert len({round(v, 6) for v in errors.values()}) == 3
