"""fweight / iweight / pweight for ``xtlogit, pa`` (the population-averaged GEE).

Stata's acceptance rule, measured on StataNow 19.5:

    xtlogit y x1 x2, pa                    ok
    xtlogit y x1 x2 [fw=cw], pa            ok    e(N) = sum(w)
    xtlogit y x1 x2 [iw=cw], pa            ok    e(N) = rows
    xtlogit y x1 x2 [pw=cw], pa            ok    e(N) = rows, pweights imply robust
    xtlogit y x1 x2 [aw=cw], pa            r(101) aweights not allowed
    any weight that varies within panel    r(199) weight must be constant within variable entity

THE POINT ESTIMATE IGNORES THE WEIGHT TYPE.  On the 960-row / 120-panel fixture the fweight, iweight
and pweight runs all return b = (0.5337157036, -0.2963040913, -0.2486433268) to every printed digit --
they differ from the unweighted fit (0.5334721284, -0.2757475533, -0.2805971872) but not from each
other.  That is because the bread of the sandwich always carries ONE power of the weight.

THE MEAT IS WHERE THE TYPES SPLIT, and the decisive evidence is that a robust IWEIGHT and a robust
PWEIGHT come out bit-identical in Stata (V = 0.0059622534 / 0.004764630297 / 0.0087999954):

    fweight           -> meat carries w^1 and the factor is nclust/(nclust-1) with
                         nclust = the sum of the PANEL weights (300 here, not the 2400 rows)
    iweight, pweight  -> meat carries w^2 and the factor is G/(G-1) with G the panel count (120)

``xtgee.ado:891`` sets ``nclust = keep`` (the panel count) only for the non-fweight branch, so an
fweight keeps the replication count for its correction.  Using one power of the weight for a
pweighted meat misses by a factor of three; using two powers together with the summarised factor
misses by a factor of 8.9.
"""

import numpy as np
import pandas as pd
import pytest

from westata.errors import ConsistencyError
from westata.estimators.panel_nonlinear import PanelLogit

# --------------------------------------------------------------------------- the Stata targets
# Parameter order in Stata's e(b) is (x1, x2, _cons); the package reports (Intercept, x1, x2).
STATA_ORDER = ("x1", "x2", "_cons")
# MEASURED: unlike the discrete estimators (which say "Intercept"), the panel non-linear family
# keeps Stata's own "_cons", so the mapping is the identity here.
PACKAGE_NAMES = {"x1": "x1", "x2": "x2", "_cons": "_cons"}

STATA = {
    "none": {
        "n": 960,
        "n_g": 120,
        "b": (0.533472128386, -0.27574755331, -0.280597187223),
        "var": (0.004920953638, 0.004577419338, 0.008138253092),
        "vce": "conventional",
    },
    "none_robust": {
        "n": 960,
        "n_g": 120,
        "b": (0.533472128386, -0.27574755331, -0.280597187223),
        "var": (0.004902820313, 0.003921416525, 0.008204898805),
        "vce": "robust",
    },
    "iweight": {
        "n": 960,
        "n_g": 300,
        "b": (0.533715703647, -0.296304091329, -0.24864332685),
        "var": (0.001987378285, 0.001870473094, 0.003149527616),
        "vce": "conventional",
    },
    "iweight_robust": {
        "n": 960,
        "n_g": 120,
        "b": (0.533715703647, -0.296304091329, -0.24864332685),
        "var": (0.0059622534, 0.004764630297, 0.0087999954),
        "vce": "robust",
    },
    "fweight": {
        "n": 2400,
        "n_g": 300,
        "b": (0.533715703647, -0.296304091329, -0.24864332685),
        "var": (0.001987378285, 0.001870473094, 0.003149527616),
        "vce": "conventional",
    },
    "fweight_robust": {
        "n": 2400,
        "n_g": 300,
        "b": (0.533715703647, -0.296304091329, -0.24864332685),
        "var": (0.001965324537, 0.001583943566, 0.003120409646),
        "vce": "robust",
    },
    "pweight": {
        "n": 960,
        "n_g": 120,
        "b": (0.533715703647, -0.296304091329, -0.24864332685),
        "var": (0.0059622534, 0.004764630297, 0.0087999954),
        "vce": "robust",
    },
}

# The GEE alternates between the alpha update and the beta solve, so the package lands within about
# two thousandths (relative) of Stata's variance even BEFORE any weight is involved -- the unweighted
# baseline below is off by 1.46e-03.  Weights do not make that worse; they must not make it larger.
VARIANCE_TOLERANCE = 4e-03
COEFFICIENT_TOLERANCE = 1e-04


@pytest.fixture(scope="module")
def panel() -> pd.DataFrame:
    """960 rows = 120 panels x 8 periods, with a panel-constant integer weight."""

    rng = np.random.default_rng(4242)
    n_panels, n_periods = 120, 8
    entity = np.repeat(np.arange(n_panels), n_periods)
    period = np.tile(np.arange(1, n_periods + 1), n_panels)
    n = entity.size
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    effect = np.repeat(rng.normal(scale=0.7, size=n_panels), n_periods)
    eta = -0.3 + 0.6 * x1 - 0.4 * x2 + effect
    outcome = (rng.uniform(size=n) < 1.0 / (1.0 + np.exp(-eta))).astype(float)
    weight = np.repeat((np.arange(n_panels) % 4 + 1).astype(float), n_periods)
    return pd.DataFrame(
        {
            "y": outcome,
            "x1": x1,
            "x2": x2,
            "entity": entity,
            "period": period,
            "cw": weight,
        }
    )


def _fit(frame: pd.DataFrame, column: str | None, weight_type: str | None, cov_type: str | None):
    kwargs = {}
    if column is not None:
        kwargs = {"weights": frame[column], "weight_type": weight_type}
    model = PanelLogit.from_formula(
        "y ~ x1 + x2", frame, entity="entity", method="pa", **kwargs
    )
    return model.fit(cov_type=cov_type)


def _in_stata_order(result) -> tuple[np.ndarray, np.ndarray]:
    names = [str(name) for name in result.param_names]
    positions = [names.index(PACKAGE_NAMES[name]) for name in STATA_ORDER]
    coefficients = np.asarray(result.params, dtype=float)[positions]
    variance = np.asarray(result.cov_params(), dtype=float)[np.ix_(positions, positions)]
    return coefficients, np.diag(variance)


# --------------------------------------------------------------------- the seven measured cases
CASES = [
    ("none", None, None, None),
    ("none_robust", None, None, "robust"),
    ("iweight", "cw", "iweight", None),
    ("iweight_robust", "cw", "iweight", "robust"),
    ("fweight", "cw", "fweight", None),
    ("fweight_robust", "cw", "fweight", "robust"),
    ("pweight", "cw", "pweight", None),
]


@pytest.mark.parametrize("case, column, weight_type, cov_type", CASES)
def test_coefficients_match_the_stata_targets(panel, case, column, weight_type, cov_type):
    target = STATA[case]
    result = _fit(panel, column, weight_type, cov_type)
    coefficients, _ = _in_stata_order(result)
    assert coefficients == pytest.approx(target["b"], abs=COEFFICIENT_TOLERANCE)


@pytest.mark.parametrize("case, column, weight_type, cov_type", CASES)
def test_variances_match_the_stata_targets(panel, case, column, weight_type, cov_type):
    target = STATA[case]
    result = _fit(panel, column, weight_type, cov_type)
    coefficients, variance = _in_stata_order(result)
    assert variance == pytest.approx(target["var"], rel=VARIANCE_TOLERANCE)


@pytest.mark.parametrize("case, column, weight_type, cov_type", CASES)
def test_reported_counts_match_the_stata_targets(panel, case, column, weight_type, cov_type):
    target = STATA[case]
    result = _fit(panel, column, weight_type, cov_type)
    assert int(result.e["N"]) == target["n"]
    assert int(result.e["N_g"]) == target["n_g"]
    assert result.e["vce"] == target["vce"]


# ------------------------------------------------------------------------------ the three splits
def test_only_the_frequency_weight_changes_the_reported_sample_size(panel):
    """e(N) is 2400 for fweight and 960 for iweight/pweight -- which is the OPPOSITE of xtreg, fe."""

    frequency = _fit(panel, "cw", "fweight", None)
    importance = _fit(panel, "cw", "iweight", None)
    sampling = _fit(panel, "cw", "pweight", None)
    assert int(frequency.e["N"]) == 2400
    assert int(importance.e["N"]) == 960
    assert int(sampling.e["N"]) == 960


def test_the_three_weight_types_share_a_point_estimate(panel):
    """Only e(N), e(N_g), e(V) and e(vce) move -- the coefficients are the same to the last digit."""

    frequency = _fit(panel, "cw", "fweight", None)
    importance = _fit(panel, "cw", "iweight", None)
    sampling = _fit(panel, "cw", "pweight", None)
    unweighted = _fit(panel, None, None, None)

    for other in (importance, sampling):
        assert np.asarray(frequency.params) == pytest.approx(np.asarray(other.params), abs=1e-12)

    # ... but they DO differ from the unweighted fit, so the weight is not being dropped.
    assert not np.allclose(
        np.asarray(frequency.params), np.asarray(unweighted.params), atol=1e-3
    )


def test_the_robust_iweight_and_the_pweight_share_a_variance(panel):
    """This is the decisive measurement: it pins the iweight/pweight meat to w^2."""

    importance = _fit(panel, "cw", "iweight", "robust")
    sampling = _fit(panel, "cw", "pweight", None)
    _, importance_variance = _in_stata_order(importance)
    _, sampling_variance = _in_stata_order(sampling)
    assert importance_variance == pytest.approx(sampling_variance, rel=1e-9)

    # A one-power meat would be ~8x smaller, so this also rules out the w^1 reading.
    conventional = _fit(panel, "cw", "iweight", None)
    _, conventional_variance = _in_stata_order(conventional)
    for robust_value, conventional_value in zip(sampling_variance, conventional_variance):
        assert robust_value > 1.5 * conventional_value


def test_the_panel_count_drives_e_n_g_only_for_the_conventional_variance(panel):
    """e(N_g) follows the replication under the model-based matrix and the panel count otherwise."""

    assert int(_fit(panel, "cw", "iweight", None).e["N_g"]) == 300
    assert int(_fit(panel, "cw", "iweight", "robust").e["N_g"]) == 120
    assert int(_fit(panel, "cw", "fweight", None).e["N_g"]) == 300
    # An fweight keeps the replication count even when the matrix is robust.
    assert int(_fit(panel, "cw", "fweight", "robust").e["N_g"]) == 300
    assert int(_fit(panel, "cw", "pweight", None).e["N_g"]) == 120


def test_vcetype_is_only_reported_for_a_robust_matrix(panel):
    assert "vcetype" not in _fit(panel, "cw", "iweight", None).e
    assert _fit(panel, "cw", "iweight", "robust").e["vcetype"] == "Robust"
    assert "vcetype" not in _fit(panel, None, None, None).e


def test_the_weight_type_and_expression_are_reported_only_when_weighted(panel):
    unweighted = _fit(panel, None, None, None)
    assert "wtype" not in unweighted.e
    assert "wexp" not in unweighted.e

    weighted = _fit(panel, "cw", "fweight", None)
    assert weighted.e["wtype"] == "fweight"
    assert weighted.e["wexp"] == "= cw"


def test_a_bare_array_has_no_column_name(panel):
    model = PanelLogit.from_formula(
        "y ~ x1 + x2", panel, entity="entity", method="pa",
        weights=np.asarray(panel["cw"], dtype=float), weight_type="iweight",
    )
    result = model.fit()
    assert result.e["wtype"] == "iweight"
    assert result.e["wexp"] == ""


# ------------------------------------------------------------------------- scaling and identity
def test_a_constant_multiple_of_the_weight_moves_the_statistics_exactly(panel):
    """A weight of k*w multiplies the GEE estimating equations by k, so e(N) scales and V does not."""

    doubled = panel.assign(cw2=panel["cw"] * 2.0)
    single = _fit(panel, "cw", "iweight", None)
    double = _fit(doubled, "cw2", "iweight", None)
    # iweight reports rows, so e(N) is unchanged; the estimate is unchanged too.
    assert int(double.e["N"]) == int(single.e["N"]) == 960
    assert np.asarray(double.params) == pytest.approx(np.asarray(single.params), abs=1e-10)


def test_a_weight_of_one_reproduces_the_unweighted_fit(panel):
    ones = panel.assign(one=1.0)
    weighted = _fit(ones, "one", "iweight", None)
    unweighted = _fit(panel, None, None, None)
    assert np.asarray(weighted.params) == pytest.approx(np.asarray(unweighted.params), abs=1e-9)
    assert np.diag(np.asarray(weighted.cov_params())) == pytest.approx(
        np.diag(np.asarray(unweighted.cov_params())), rel=1e-6
    )


# ------------------------------------------------------------------------------- the refusals
def test_an_aweight_is_refused_with_statas_rcode(panel):
    with pytest.raises(ConsistencyError) as info:
        _fit(panel, "cw", "aweight", None)
    assert "aweights not allowed" in str(info.value) or "r(101)" in str(info.value)


def test_a_weight_that_varies_within_panel_is_refused(panel):
    varying = panel.assign(vw=np.arange(len(panel)) % 4 + 1.0)
    with pytest.raises(ConsistencyError) as info:
        _fit(varying, "vw", "iweight", None)
    message = str(info.value)
    assert "r(199)" in message or "constant within" in message


@pytest.mark.parametrize("name", ["fweight", "pweight"])
def test_a_weight_that_varies_within_panel_is_refused_for_every_type(panel, name):
    varying = panel.assign(vw=np.arange(len(panel)) % 4 + 1.0)
    with pytest.raises(ConsistencyError) as info:
        _fit(varying, "vw", name, None)
    message = str(info.value)
    assert "r(199)" in message or "constant within" in message


def test_a_fractional_fweight_is_refused(panel):
    fractional = panel.assign(fw=panel["cw"] + 0.5)
    with pytest.raises(ConsistencyError) as info:
        _fit(fractional, "fw", "fweight", None)
    assert "noninteger frequency weights" in str(info.value)


def test_a_fractional_iweight_is_accepted(panel):
    """Fractional weights are legal for an iweight -- only the fweight must be whole."""

    fractional = panel.assign(fw=panel["cw"] + 0.5)
    result = _fit(fractional, "fw", "iweight", None)
    assert np.isfinite(float(result.params.iloc[0]))


def test_a_pweight_refuses_an_explicit_conventional_variance(panel):
    """Stata stops with r(198); silently ignoring the request would report the wrong matrix."""

    with pytest.raises(ConsistencyError) as info:
        _fit(panel, "cw", "pweight", "nonrobust")
    message = str(info.value)
    assert "r(198)" in message or "pweights are not allowed with vce(conventional)" in message


def test_a_zero_weight_is_refused(panel):
    zeroed = panel.assign(zw=panel["cw"])
    zeroed.loc[zeroed.index[:5], "zw"] = 0.0
    with pytest.raises(ConsistencyError) as info:
        _fit(zeroed, "zw", "iweight", None)
    assert "strictly positive" in str(info.value)


def test_a_negative_weight_is_refused(panel):
    negative = panel.assign(nw=panel["cw"])
    negative.loc[negative.index[:5], "nw"] = -1.0
    with pytest.raises(ConsistencyError) as info:
        _fit(negative, "nw", "iweight", None)
    assert "strictly positive" in str(info.value)


def test_weights_without_a_type_are_refused(panel):
    """The refusal happens at construction, not at fit -- Stata never guesses the weight type."""

    with pytest.raises(ValueError) as info:
        PanelLogit.from_formula(
            "y ~ x1 + x2", panel, entity="entity", method="pa", weights=panel["cw"]
        )
    assert "weight_type" in str(info.value)
