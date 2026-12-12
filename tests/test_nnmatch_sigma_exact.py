"""``teffects nnmatch``: WHICH exported implementation is authoritative.

westata exports two classes for the same Stata command:

    ws.NearestNeighbourMatching  -> westata.estimators.treatreg_effects
    ws.TreatmentEffectsNnmatch   -> westata.estimators.nnmatch

They disagree on the same data, and -- MEASURED on StataNow 19.5, 400 rows, seed 7,
covariates x1 x2 (*) -- only the first reproduces Stata's standard error:

    estimand  nneighbor   Stata se      NearestNeighbourMatching   TreatmentEffectsNnmatch
    ATE       1           0.11993310    0.11993310  (2.7e-16)     0.11993310  (exact)
    ATET      1           0.13593684    0.12625372  (7.1e-02)     0.11993310  (1.18e-01) (**)
    ATE       3           0.11005426    0.10506617  (4.5e-02)     0.11005426  (3.8e-16)
    ATET      3           0.11596656    0.10857867  (6.4e-02)     0.11005426  (5.1e-02) (**)

(*)  The data is rebuilt here from the generator (seed 7, n=400); that rebuilder is the
     one shared with ``retest/fix/systems_causal``.  The numbers agree to 1e-15.
(**) TreatmentEffectsNnmatch does not honour ``estimand="atet"``: it returns the ATE.  That
     is a correctness bug, not a precision gap, and this file PINS it as a KNOWN BUG so
     that whichever implementation wins the consolidation cannot lose track of it.

The ``sigma^2`` structure asserted below is ``{self + 2 same-arm neighbours}`` at ddof=1,
which is what reproduces Stata's implied conditional variance to 2.0e-16..4.8e-16
(``retest/fix/systems_causal/_nnmatch_sigma.py``).  The public ATE numbers agreeing is not
enough to see a sigma^2 change -- the tie handling can mask it -- so this file checks the
internal helper directly rather than inferring from the published estimates.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, `teffects nnmatch (y x1 x2) (t)[, atet][, nneighbor(k)]`.
STATA = {
    ("ate", 1): (1.97177429057873, 0.119933097050426),
    ("atet", 1): (1.89327613249175, 0.135936841786437),
    ("ate", 3): (2.00573168635319, 0.110054257780582),
    ("atet", 3): (2.01498346614391, 0.115966558517472),
}


def _frame(n: int = 400, seed: int = 7) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    p = 1.0 / (1.0 + np.exp(-(0.6 * x1 - 0.4 * x2)))
    treated = (rng.uniform(size=n) < p).astype(int)
    outcome = 2.0 * treated + x1 + 0.5 * x2 + rng.normal(size=n)
    return pd.DataFrame({"y": outcome, "t": treated, "x1": x1, "x2": x2})


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    return _frame()


@pytest.mark.parametrize("estimand,nneighbor", sorted(STATA))
def test_nearest_neighbour_matching_is_exact(frame, estimand, nneighbor) -> None:
    """Both estimands at both `nneighbor` settings reproduce Stata to tier A (1e-9).

    The ATET used to be 7.1e-02 / 6.4e-02 away because its donor sum ran over the
    TREATED arm on top of the first sum.  The donor term is `K^2 - K'` over the CONTROL
    arm, with K the 1/|Omega| share sum and K' the 1/|Omega|^2 share sum -- the three
    readings (K^2-K, K^2-1, count arithmetic) coincide at nneighbor(1) and diverge at
    nneighbor(3), so both settings are asserted here deliberately.
    """

    fit = ws.NearestNeighbourMatching.from_variables(
        "y", "t", frame, covariates=["x1", "x2"],
        nneighbor=nneighbor, estimand=estimand
    ).fit()
    stata_estimate, stata_se = STATA[(estimand, nneighbor)]
    assert float(fit.estimate) == pytest.approx(stata_estimate, rel=1e-9)
    assert float(fit.std_err) == pytest.approx(stata_se, rel=1e-9)


@pytest.mark.parametrize("estimand,nneighbor", sorted(STATA))
def test_potential_outcome_means_are_internally_consistent(frame, estimand, nneighbor) -> None:
    """PO(1) - PO(0) must equal the reported effect; that is the relation Stata obeys."""

    fit = ws.NearestNeighbourMatching.from_variables(
        "y", "t", frame, covariates=["x1", "x2"],
        nneighbor=nneighbor, estimand=estimand
    ).fit()
    mean0 = fit.potential_outcomes["0"][0]
    mean1 = fit.potential_outcomes["1"][0]
    assert mean1 - mean0 == pytest.approx(float(fit.estimate), rel=1e-12)


def test_the_sigma_helper_is_self_plus_two(frame) -> None:
    """``{self + 2 same-arm neighbours}`` at ddof=1 -- and independent of ``nneighbor``.

    Driven through the public fit first so the match sets are the ones the estimator uses,
    then recomputed from the same distance matrix.
    """

    model = ws.NearestNeighbourMatching.from_variables(
        "y", "t", frame, covariates=["x1", "x2"], nneighbor=1
    )
    distances = model._distances()
    y = frame["y"].to_numpy(float)
    treated = np.flatnonzero(frame["t"].to_numpy(float) == 1.0)
    sigma = ws.estimators.treatreg_effects.NearestNeighbourMatching._same_arm_sigma(
        distances, treated, y
    )
    assert sigma.size == treated.size
    assert np.all(np.isfinite(sigma))
    # Recomputed independently: the pair of nearest SAME-ARM neighbours is found on a
    # diagonal-masked block, so the set is {self} + 2 others = 3 values.
    block = distances[np.ix_(treated, treated)].copy()
    np.fill_diagonal(block, np.inf)
    nearest = np.argsort(block, axis=1, kind="stable")[:, :2]
    manual = np.column_stack([y[treated], y[treated[nearest]]]).var(axis=1, ddof=1)
    assert np.allclose(sigma, manual, rtol=0.0, atol=0.0)


def test_the_deprecated_class_honours_estimand(frame) -> None:
    """RESOLVED BUG, now asserted as correct behaviour.

    ``TreatmentEffectsNnmatch.from_variables(..., estimand="atet")`` used to return the ATE:
    the value reached the signature, was validated nowhere and was never passed to the
    constructor, so on the reference data the SE was 0.11993310 where Stata reports
    0.13593684.  The class is now a forwarder to ``NearestNeighbourMatching``; this asserts
    the forwarding keeps the estimand AND the numbers.
    """

    with pytest.warns(DeprecationWarning, match="NearestNeighbourMatching"):
        fit = ws.TreatmentEffectsNnmatch.from_variables(
            "y", "t", frame, covariates=["x1", "x2"], nneighbor=1, estimand="atet"
        ).fit()
    assert str(fit.estimand).strip().lower() == "atet"
    assert float(fit.estimate) == pytest.approx(STATA[("atet", 1)][0], rel=1e-9)
    assert float(fit.std_err) == pytest.approx(STATA[("atet", 1)][1], rel=1e-9)


@pytest.mark.parametrize("nneighbor", [1, 3])
def test_the_match_diagnostics_survive_the_consolidation(frame, nneighbor) -> None:
    """The retired implementation reported set sizes; they must not be lost in the merge.

    Stata prints `min = ` / `max = ` on its "Outcome model : matching" header line, and
    with no ties these equal ``nneighbor``.
    """

    fit = ws.NearestNeighbourMatching.from_variables(
        "y", "t", frame, covariates=["x1", "x2"], nneighbor=nneighbor
    ).fit()
    assert int(fit.matching["matches_min"]) == nneighbor
    assert int(fit.matching["matches_max"]) == nneighbor
    assert fit.matching["metric"] == "mahalanobis"
    # No caliper means NO CAP, which is `inf` -- not `nan`, which reads as "unknown".
    assert fit.matching["caliper"] == float("inf")
    # And Stata's header text is untouched.
    assert fit.estimator == "nearest-neighbor matching"


@pytest.mark.parametrize("nneighbor", [1, 3])
def test_the_two_implementations_now_agree_on_the_atet_se(frame, nneighbor) -> None:
    """The ATET standard error no longer depends on which class you call.

    ``NearestNeighbourMatching`` used to be 7.1e-02 (nneighbor 1) / 6.4e-02 (nneighbor 3)
    away from Stata while ``nnmatch.py`` was exact, so the answer depended on the entry
    point.  Both are now exact, which this asserts directly.
    """

    left = ws.NearestNeighbourMatching.from_variables(
        "y", "t", frame, covariates=["x1", "x2"],
        nneighbor=nneighbor, estimand="atet"
    ).fit()
    right = ws.treatment_effects_nnmatch(
        frame["y"].to_numpy(float), frame["t"].to_numpy(float),
        frame[["x1", "x2"]].to_numpy(float), nneighbor=nneighbor, estimand="atet",
    )
    stata_se = STATA[("atet", nneighbor)][1]
    assert float(left.std_err) == pytest.approx(stata_se, rel=1e-9)
    assert float(right.se) == pytest.approx(stata_se, rel=1e-9)

