"""``var vce(robust)``: the option was declared, accepted, and then never read.

Audit 7.3 flagged ``vce(unadjusted/robust)`` as "疑似未接线，需人工复核". The suspicion was correct:
``VAR.fit`` declared ``cov_type`` and ``cov_kwds`` in its signature and its body never mentioned them, so
``fit(cov_type="robust")`` returned the UNADJUSTED covariance with no signal.

MEASURED on StataNow 19.5 (300 observations, bivariate VAR(1) on the fixture data):

    var y1 y2, lags(1)                first coefficient's se  .04718804
    var y1 y2, lags(1) vce(robust)    first coefficient's se  .04711677

Ours reproduces both to every printed digit.

WHY THE DEFECT WAS INVISIBLE: the two differ by 0.15%. A caller comparing against Stata's DEFAULT output saw
agreement whether or not the option did anything, and a caller who asked for robust had no way to tell from the
numbers that they had not received it.

THE ROBUST FORM IS WHITE'S:

    V = (Z'Z)^-1 [ sum_t (z_t z_t') (x) (e_t e_t') ] (Z'Z)^-1

with the design built in Stata's layout -- every lag block first, the constant LAST.

TWO THINGS THAT WENT WRONG BUILDING IT, both worth recording because neither produced a crash:

1. ``self._result.exog`` is a SCALAR on statsmodels' ``VARResults`` (the model carries the data, not a design
   matrix), so the regressors have to be rebuilt from ``model.endog``.

2. ``stata_cov_params`` re-permutes through ``_stata_row_order()``, which maps the STATSMODELS order onto Stata's.
   The robust matrix is ALREADY in Stata's order because of how its design was built, so re-permuting it moved
   entries and produced .04342057 against the .04711677 the same object reported from ``cov_params``. A covariance
   that disagrees with itself depending on which accessor you read is the kind of defect that survives review.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"unadjusted": 0.04718804, "robust": 0.04711677}


def _frame(seed: int = 4401, n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    y1 = np.zeros(n)
    y2 = np.zeros(n)
    for t in range(1, n):
        y1[t] = 0.5 * y1[t - 1] + 0.2 * y2[t - 1] + rng.normal()
        y2[t] = 0.3 * y1[t - 1] + 0.4 * y2[t - 1] + rng.normal()
    return pd.DataFrame({"y1": y1, "y2": y2})


def _fit(**kwargs):
    return ws.VAR(_frame()[["y1", "y2"]], lags=1).fit(**kwargs)


def test_the_unadjusted_fit_matches_stata() -> None:
    """The fixture guard: the robust comparison is only meaningful if the default is right."""

    assert float(np.asarray(_fit().bse, dtype=float)[0]) == pytest.approx(
        STATA["unadjusted"], abs=1e-8
    )


def test_robust_is_accepted() -> None:
    """THE FEATURE: the parameter existed before but was ignored."""

    assert _fit(cov_type="robust") is not None


def test_the_robust_standard_error_matches_stata() -> None:
    """THE CHECK THAT PROVES THE OPTION IS NOW READ. Before the fix this returned .04718804 -- the unadjusted
    number -- which is only 0.15% away from the right answer."""

    assert float(np.asarray(_fit(cov_type="robust").bse, dtype=float)[0]) == pytest.approx(
        STATA["robust"], abs=1e-8
    )


def test_robust_differs_from_unadjusted() -> None:
    """A guard against the option being accepted and ignored again: if it were, these two would be equal."""

    plain = float(np.asarray(_fit().bse, dtype=float)[0])
    robust = float(np.asarray(_fit(cov_type="robust").bse, dtype=float)[0])
    assert robust != pytest.approx(plain, abs=1e-10)


def test_the_point_estimates_do_not_move() -> None:
    """`vce()` is a variance option; a changed coefficient would mean it leaked into the estimate."""

    plain = np.asarray(_fit().params, dtype=float)
    robust = np.asarray(_fit(cov_type="robust").params, dtype=float)
    assert np.allclose(plain, robust, atol=0.0)


def test_bse_agrees_with_cov_params() -> None:
    """THE SELF-CONSISTENCY CHECK THAT CAUGHT THE RE-PERMUTATION BUG. `bse` is the diagonal of the covariance
    taken in Stata's order; after an incorrect re-permutation the same object reported .04342057 from `bse` and
    .04711677 from `cov_params`."""

    fitted = _fit(cov_type="robust")
    from_diagonal = float(np.sqrt(np.diag(fitted.cov_params))[0])
    from_bse = float(np.asarray(fitted.bse, dtype=float)[0])
    assert from_bse == pytest.approx(from_diagonal, abs=1e-12)


def test_an_unknown_cov_type_is_refused() -> None:
    """A typo must not look like a successful fit -- the same rule `VAR.fit` already applies to unknown keywords."""

    with pytest.raises(ValueError, match="cov_type"):
        _fit(cov_type="hc3")


def test_the_accepted_spellings_are_aliases_of_the_two_real_ones() -> None:
    """`unadjusted`/`conventional` and `robust`/`white` are the same request; Stata's `var` has exactly two."""

    plain = float(np.asarray(_fit(cov_type="nonrobust").bse, dtype=float)[0])
    assert plain == pytest.approx(STATA["unadjusted"], abs=1e-8)
    robust = float(np.asarray(_fit(cov_type="white").bse, dtype=float)[0])
    assert robust == pytest.approx(STATA["robust"], abs=1e-8)


def test_the_default_is_still_unadjusted() -> None:
    """`cov_type=None` must reproduce the historical output exactly, or every existing caller's numbers move."""

    assert np.allclose(
        np.asarray(_fit().bse, dtype=float), np.asarray(_fit(cov_type=None).bse, dtype=float), atol=0.0
    )


def test_cov_kwds_is_refused_instead_of_silently_ignored() -> None:
    """R2.6: the parameter used to be declared but never read, so a cluster request returned the
    unadjusted covariance with no signal. Stata's `var` has no cluster/HAC vce, so the honest answer is
    a refusal that points at the two vces it does support -- not a silent no-op."""

    import westata as ws

    with pytest.raises(ws.UnsupportedError, match="cov_kwds"):
        _fit(cov_kwds={"groups": np.arange(len(_frame()))})


def test_ssc_is_refused_instead_of_silently_ignored() -> None:
    """`ml` already selects the small-sample convention (ML vs dfk); a second, conflicting knob that
    does nothing is the same silent-no-op defect as the unread cov_kwds."""

    import westata as ws

    with pytest.raises(ws.UnsupportedError, match="ssc"):
        _fit(ssc=ws.ssc(adj=False))


def test_empty_cov_kwds_is_harmless() -> None:
    """An empty mapping carries no request, so it must not trip the new guard -- R2.1 callers that pass
    `fit(None, {})` for signature uniformity still work."""

    assert np.allclose(
        np.asarray(_fit(cov_kwds={}).bse, dtype=float),
        np.asarray(_fit().bse, dtype=float),
        atol=0.0,
    )
