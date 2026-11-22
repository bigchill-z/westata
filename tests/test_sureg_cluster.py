"""``sureg ..., vce(cluster g)``: Stata offers it, and two separate guards blocked it here.

The audit recorded ``vce(cluster/bootstrap/jackknife)`` as unimplemented. Stata's behaviour is more
specific than that:

    sureg (y1 x1) (y2 x2), vce(cluster g)      ACCEPTED
    sureg (y1 x1) (y2 x2), vce(bootstrap)      r(198) "vcetype bootstrap not allowed"
    sureg (y1 x1) (y2 x2), small               ACCEPTED

so ``cluster`` was a real gap while ``bootstrap`` is parity. MEASURED on StataNow 19.5 (400 rows, 10
clusters, order ``y1:x1, y1:_cons, y2:x2, y2:_cons``)::

    unadjusted      0.04085106  0.04873416  0.05179768  0.06244505
    vce(robust)     0.04150208  0.04875585  0.05249266  0.06285916
    vce(cluster g)  0.02557197  0.03919306  0.05219215  0.06643987

TWO things had to be fixed, and each hid the other:

* ``_resolve_cov_type`` rejected ANY ``cov_kwds`` up front, before it ever looked at ``cov_type``.
  That made ``vce(cluster g)`` unreachable no matter what the rest of the function said.
* ``e(vce)`` was hardcoded ``"unadjusted"``, so a clustered or robust fit carried the right numbers
  under the wrong label.

THE CLUSTER SANDWICH CARRIES NO ``G/(G-1)`` HERE. Adding the usual factor made every standard error
1.0541x too large, and ``sqrt(10/9) = 1.0541`` -- the factor appeared as its own square root because
it multiplies a covariance whose scale is already set. Removing it matched Stata to every digit.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError, UnsupportedError

#: StataNow 19.5, order (y1:x1, y1:_cons, y2:x2, y2:_cons).
STATA = {
    "unadjusted": [0.04085106, 0.04873416, 0.05179768, 0.06244505],
    "robust": [0.04150208, 0.04875585, 0.05249266, 0.06285916],
    "cluster": [0.02557197, 0.03919306, 0.05219215, 0.06643987],
}


def _frame(seed: int = 8801) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 400
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    e1 = rng.normal(size=n)
    e2 = 0.6 * e1 + rng.normal(size=n)
    return pd.DataFrame(
        {
            "y1": 1.0 + 0.5 * x1 + e1,
            "y2": 2.0 - 0.4 * x2 + e2,
            "x1": x1,
            "x2": x2,
            "g": np.arange(n) % 10,
        }
    )


def _fit(**kwargs):
    frame = _frame()
    if kwargs.get("cov_type") == "cluster":
        kwargs.setdefault("cov_kwds", {"groups": frame["g"].to_numpy()})
    return ws.SeeminglyUnrelatedRegress.from_formula(["y1 ~ x1", "y2 ~ x2"], frame).fit(
        **kwargs
    )


def _errors(result) -> np.ndarray:
    return np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))


@pytest.mark.parametrize("label", ["base", "robust", "cluster"])
def test_sureg_matches_stata(label: str) -> None:
    request = {"base": {}, "robust": {"cov_type": "robust"},
               "cluster": {"cov_type": "cluster"}}[label]
    # The constant table uses STATA'S name for the model-based matrix ("unadjusted").
    stata_key = "unadjusted" if label == "base" else label
    # rtol 1e-6: the targets carry Stata's eight printed decimals, so its own rounding is ~5e-9.
    np.testing.assert_allclose(_errors(_fit(**request)), STATA[stata_key], rtol=1e-6)


@pytest.mark.parametrize(
    "kwargs,expected",
    [({}, "unadjusted"), ({"cov_type": "robust"}, "robust"),
     ({"cov_type": "cluster"}, "cluster")],
)
def test_e_vce_reports_the_resolved_estimator(kwargs: dict, expected: str) -> None:
    """It was hardcoded "unadjusted", so two of the three fits mislabelled themselves."""

    assert _fit(**kwargs).e["vce"] == expected


def test_cluster_needs_the_group_labels() -> None:
    with pytest.raises(ConsistencyError, match="groups|clusters|cluster"):
        ws.SeeminglyUnrelatedRegress.from_formula(
            ["y1 ~ x1", "y2 ~ x2"], _frame()
        ).fit(cov_type="cluster")


def test_cluster_labels_must_match_the_row_count() -> None:
    frame = _frame()
    with pytest.raises(ConsistencyError, match="entries|observations"):
        ws.SeeminglyUnrelatedRegress.from_formula(
            ["y1 ~ x1", "y2 ~ x2"], frame
        ).fit(cov_type="cluster", cov_kwds={"groups": np.arange(7)})


def test_cluster_needs_at_least_two_groups() -> None:
    frame = _frame()
    with pytest.raises(ConsistencyError, match="two clusters"):
        ws.SeeminglyUnrelatedRegress.from_formula(
            ["y1 ~ x1", "y2 ~ x2"], frame
        ).fit(cov_type="cluster", cov_kwds={"groups": np.zeros(len(frame))})


def test_bootstrap_is_still_refused() -> None:
    """MEASURED: Stata rejects it too (r198 'vcetype bootstrap not allowed'), so this is parity."""

    with pytest.raises(UnsupportedError, match="cov_type|not implemented"):
        _fit(cov_type="bootstrap")


def test_the_three_vces_are_three_different_matrices() -> None:
    base, robust, cluster = _errors(_fit()), _errors(_fit(cov_type="robust")), _errors(
        _fit(cov_type="cluster")
    )
    assert not np.allclose(base, robust, rtol=1e-6)
    assert not np.allclose(base, cluster, rtol=1e-6)
    assert not np.allclose(robust, cluster, rtol=1e-6)


def test_the_point_estimates_do_not_move() -> None:
    base = np.asarray(_fit().params, dtype=float)
    for kwargs in ({"cov_type": "robust"}, {"cov_type": "cluster"}):
        moved = np.asarray(_fit(**kwargs).params, dtype=float)
        np.testing.assert_allclose(moved, base, rtol=1e-10)


def test_no_extra_small_sample_factor_is_applied_to_the_cluster_vce() -> None:
    """A regression guard on a factor that was added and had to be removed.

    ``G/(G-1)`` made every clustered standard error 1.0541x too large -- exactly ``sqrt(10/9)`` --
    because it multiplies a covariance whose scale is already set.
    """

    clustered = _errors(_fit(cov_type="cluster"))
    np.testing.assert_allclose(clustered, STATA["cluster"], rtol=1e-7)
    inflated = np.asarray(STATA["cluster"]) * np.sqrt(10.0 / 9.0)
    assert not np.allclose(clustered, inflated, rtol=1e-4)


def test_a_cov_kwds_without_cluster_is_still_refused() -> None:
    """The guard did not disappear; it moved AFTER the cov_type resolution."""

    with pytest.raises(UnsupportedError, match="cov_kwds|cluster"):
        _fit(cov_kwds={"groups": np.arange(400)})
