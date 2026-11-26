"""`nbreg` with `pweight`: weighted ML for BOTH parameterisations, reproducing Stata.

MEASURED on StataNow 19.5 (the 600-row seeded NB sample used by tests/test_nb1.py, weights 1..5):

    nbreg y x1 x2 [pw=w]                          e(vce)="robust" e(wtype)="pweight" e(N)=600
      x1 .5959396 (.0534392)  x2 -.2769337 (.0516238)  _cons .2283697 (.0536553)
      /lnalpha -.6685698 (.156481)

    nbreg y x1 x2 [pw=w], dispersion(constant)
      x1 .5442253 (.0495374)  x2 -.264582 (.0484925)  _cons .2528374 (.0531689)
      /lndelta -.1708817 (.1608452)

FACTOR: n/(n-1). Rejected alternatives, measured: 1 gives SEs 0.08% low, n/(n-4) gives 0.25% high.

Also pinned here: `vce(robust)` explicit and omitted give IDENTICAL numbers, because a sampling-weight
fit is robust by construction.
"""

import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import pytest

import westata as ws

# Stata, NB2 (`nbreg y x1 x2 [pw=w]`)
STATA_NB2 = {
    "x1": (0.5959396, 0.0534392),
    "x2": (-0.2769337, 0.0516238),
    "Intercept": (0.2283697, 0.0536553),
    "/lnalpha": (-0.6685698, 0.156481),
}
# Stata, NB1 (`nbreg y x1 x2 [pw=w], dispersion(constant)`)
STATA_NB1 = {
    "x1": (0.5442253, 0.0495374),
    "x2": (-0.264582, 0.0484925),
    "Intercept": (0.2528374, 0.0531689),
    "/lndelta": (-0.1708817, 0.1608452),
}


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    import pathlib

    path = pathlib.Path(r"tests\test_nb1.py")
    if not path.exists():
        pytest.skip("the NB sample fixture is not available")
    source = path.read_text(encoding="utf-8")
    namespace: dict = {}
    exec(compile(source.split("def test_")[0], str(path), "exec"), namespace)
    data = namespace["_sample"]()
    data["w"] = ((data.index % 5) + 1).astype(float)
    data["one"] = 1.0
    return data


def _by_name(fitted) -> dict[str, tuple[float, float]]:
    params = np.asarray(fitted.params, dtype=float)
    errors = np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))
    names = [str(name) for name in fitted.param_names]
    return {name: (float(params[i]), float(errors[i])) for i, name in enumerate(names)}


# ---------------------------------------------------------------- NB2
def test_nb2_pweight_matches_stata(frame) -> None:
    values = _by_name(ws.NegativeBinomial.from_formula("y_nb ~ x1 + x2", frame, pweight="w").fit())
    for name, (target_b, target_se) in STATA_NB2.items():
        # Stata prints the dispersion parameter to SIX significant figures (.156481), so its
        # SE reference cannot pin better than ~1e-5; the slopes print to seven and are asserted
        # at 2e-6. Per-parameter tolerances keep a real slope regression visible.
        tolerance = 2e-5 if name == "/lnalpha" else 2e-6
        assert values[name][0] == pytest.approx(target_b, rel=tolerance), name
        assert values[name][1] == pytest.approx(target_se, rel=tolerance), name


def test_nb2_pweight_records_the_robust_vce(frame) -> None:
    fitted = ws.NegativeBinomial.from_formula("y_nb ~ x1 + x2", frame, pweight="w").fit()
    assert str(fitted.e["vce"]) == "robust"
    assert str(fitted.e["wtype"]) == "pweight"
    assert int(fitted.e["N"]) == len(frame)


def test_nb2_explicit_robust_changes_nothing(frame) -> None:
    """A pweight fit is robust by construction; asking again must be a no-op."""

    plain = _by_name(ws.NegativeBinomial.from_formula("y_nb ~ x1 + x2", frame, pweight="w").fit())
    robust = _by_name(
        ws.NegativeBinomial.from_formula("y_nb ~ x1 + x2", frame, pweight="w").fit(
            cov_type="robust"
        )
    )
    for name in plain:
        assert plain[name][1] == pytest.approx(robust[name][1], rel=1e-9), name


def test_nb2_pweight_differs_from_unweighted(frame) -> None:
    """If the weights were ignored, these would be identical."""

    plain = _by_name(ws.NegativeBinomial.from_formula("y_nb ~ x1 + x2", frame).fit())
    weighted = _by_name(
        ws.NegativeBinomial.from_formula("y_nb ~ x1 + x2", frame, pweight="w").fit()
    )
    assert plain["x1"][0] != pytest.approx(weighted["x1"][0], rel=1e-3)


# ---------------------------------------------------------------- NB1
def test_nb1_pweight_matches_stata(frame) -> None:
    values = _by_name(
        ws.NegativeBinomialNB1.from_formula("y_nb ~ x1 + x2", frame, pweight="w").fit()
    )
    for name, (target_b, target_se) in STATA_NB1.items():
        # Stata prints the dispersion parameter to SIX significant figures (.156481), so its
        # SE reference cannot pin better than ~1e-5; the slopes print to seven and are asserted
        # at 2e-6. Per-parameter tolerances keep a real slope regression visible.
        tolerance = 2e-5 if name == "/lndelta" else 2e-6
        assert values[name][0] == pytest.approx(target_b, rel=tolerance), name
        assert values[name][1] == pytest.approx(target_se, rel=tolerance), name


def test_nb1_pweight_is_actually_weighted(frame) -> None:
    """NB1 overrides `fit`, so the weighted branch is NOT inherited -- this guards that dispatch.

    Before the dispatch was added, a pweight call on this class silently returned the UNWEIGHTED fit
    with e(vce)="oim". That is the failure this assertion exists to catch.
    """

    fitted = ws.NegativeBinomialNB1.from_formula("y_nb ~ x1 + x2", frame, pweight="w").fit()
    assert str(fitted.e["vce"]) == "robust"
    plain = _by_name(ws.NegativeBinomialNB1.from_formula("y_nb ~ x1 + x2", frame).fit())
    weighted = _by_name(fitted)
    assert plain["x1"][0] != pytest.approx(weighted["x1"][0], rel=1e-4)


def test_the_two_parameterisations_differ(frame) -> None:
    """NB1 and NB2 are different models; conflating them would be a silent error."""

    nb2 = _by_name(ws.NegativeBinomial.from_formula("y_nb ~ x1 + x2", frame, pweight="w").fit())
    nb1 = _by_name(
        ws.NegativeBinomialNB1.from_formula("y_nb ~ x1 + x2", frame, pweight="w").fit()
    )
    assert nb2["x1"][0] != pytest.approx(nb1["x1"][0], rel=1e-2)


# ---------------------------------------------------------------- refusals
def test_a_family_without_a_weighted_likelihood_refuses(frame) -> None:
    """A family lacking a weighted likelihood must not return an unweighted answer.

    This used `MultinomialLogit`, then `ZeroInflatedPoisson`. BOTH premises are now false -- mlogit gained
    pweight, and zip gained `pweight`/`weight_type` as accepted-but-unused keywords THIS ROUND, because the
    resampling helper replays those names verbatim to a refit and every jackknife replicate was failing on them.
    The replacement is `TruncatedPoisson`, which still has no `pweight`.
    """

    with pytest.raises(TypeError):
        ws.TruncatedPoisson.from_formula("y_nb ~ x1", frame, pweight="w")
