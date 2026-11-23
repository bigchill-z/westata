"""``teffects ..., vce()``: only ``cluster`` changes the number; ``robust`` IS the default.

MEASURED on StataNow 19.5 (400 rows in 20 clusters), ``teffects ipw (y) (tr x1 x2)``::

    (default)        se = 0.1068720313
    vce(robust)      se = 0.1068720313    <- byte-identical to the default
    vce(cluster g)   se = 0.1034315263

That ``vce(robust)`` reproduces the default exactly is the finding that makes this cheap: the
influence-function variance this package already reports IS Stata's robust variance for ``teffects``.
Only ``cluster`` needs real work.

TWO MEASURED DETAILS IN THE CLUSTER FORMULA:

* **No ``G/(G-1)``.** Both candidates were checked against Stata's own number::

      sum(cluster_total^2) / n^2            0.1034315263   <- matches
      G/(G-1) * sum(cluster_total^2) / n^2  0.1061185069   <- 2.6% too large

  ``teffects`` keeps the plain ``1/n`` normalisation throughout, the same reason ``_influence_se``
  avoids ``ddof=1``. The classic cluster sandwich's finite-sample factor does not appear.

* **One total per cluster, not one per observation.** Writing each cluster total back over its members
  and summing squares counts every total ``size`` times; measured, that inflated the standard error by
  roughly ``sqrt(cluster size)`` -- 0.4762 against 0.1034.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError

#: StataNow 19.5.
STATA_IPW_DEFAULT = 0.1068720313
STATA_IPW_CLUSTER = 0.1034315263
STATA_AIPW_DEFAULT = 0.1082812221
STATA_AIPW_CLUSTER = 0.1067595272
STATA_RA_CLUSTER = (2.0812365238, 0.1008251716)


def _frame(seed: int = 9901) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 400
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    probability = 1.0 / (1.0 + np.exp(-(-0.2 + 0.8 * x1 + 0.3 * x2)))
    treated = (rng.uniform(size=n) < probability).astype(float)
    y = 1.0 + 2.0 * treated + 0.5 * x1 + 0.3 * x2 + rng.normal(size=n)
    clusters = rng.integers(0, 20, size=n)
    return pd.DataFrame({"y": y, "tr": treated, "x1": x1, "x2": x2, "g": clusters})


def _model(cls):
    return cls.from_variables("y", "tr", _frame(), covariates=["x1", "x2"])


def test_ipw_default_matches_stata() -> None:
    assert float(_model(ws.IPW).fit().std_err) == pytest.approx(
        STATA_IPW_DEFAULT, rel=1e-9
    )


def test_ipw_robust_equals_the_default() -> None:
    """THE KEY FINDING: `vce(robust)` needs no computation -- it IS the default here."""

    model = _model(ws.IPW)
    default = float(model.fit().std_err)
    robust = float(model.fit(vce="robust").std_err)
    assert robust == pytest.approx(default, rel=1e-15)
    assert robust == pytest.approx(STATA_IPW_DEFAULT, rel=1e-9)


def test_ipw_cluster_matches_stata() -> None:
    frame = _frame()
    result = _model(ws.IPW).fit(vce="cluster", clusters=frame["g"])
    assert float(result.std_err) == pytest.approx(STATA_IPW_CLUSTER, rel=1e-9)


def test_clustering_actually_changes_the_standard_error() -> None:
    """A guard: if `vce`/`clusters` were parsed and dropped the two would coincide."""

    frame = _frame()
    model = _model(ws.IPW)
    default = float(model.fit().std_err)
    clustered = float(model.fit(vce="cluster", clusters=frame["g"]).std_err)
    assert abs(default - clustered) > 1e-6


def test_aipw_cluster_matches_stata() -> None:
    frame = _frame()
    model = _model(ws.AIPW)
    assert float(model.fit().std_err) == pytest.approx(STATA_AIPW_DEFAULT, rel=1e-9)
    assert float(model.fit(vce="cluster", clusters=frame["g"]).std_err) == pytest.approx(
        STATA_AIPW_CLUSTER, rel=1e-9
    )


def test_regression_adjustment_clusters_match_stata() -> None:
    """`ra` takes the same path, so the family stays consistent."""

    frame = _frame()
    result = ws.RegressionAdjustment.from_variables(
        "y", "tr", frame, covariates=["x1", "x2"]
    ).fit(vce="cluster", clusters=frame["g"])
    assert float(result.estimate) == pytest.approx(STATA_RA_CLUSTER[0], rel=1e-9)
    assert float(result.std_err) == pytest.approx(STATA_RA_CLUSTER[1], rel=1e-9)


def test_the_cluster_factor_is_absent() -> None:
    """Pinning the formula: adding `G/(G-1)` would move the answer 2.6% and break the match.

    Computed here from the same influence function so the arithmetic is explicit rather than
    implied by the tolerance.
    """

    frame = _frame()
    model = _model(ws.IPW)
    clustered = float(model.fit(vce="cluster", clusters=frame["g"]).std_err)
    labels = frame["g"].to_numpy()
    count = float(np.unique(labels).size)
    # What the answer WOULD be with the finite-sample factor applied.
    with_factor = clustered * np.sqrt(count / (count - 1.0))
    assert with_factor == pytest.approx(0.1061185069, rel=1e-6)
    assert with_factor != pytest.approx(STATA_IPW_CLUSTER, rel=1e-5)


def test_cluster_without_labels_is_refused() -> None:
    with pytest.raises(Exception, match="clusters"):
        _model(ws.IPW).fit(vce="cluster")


def test_wrong_length_clusters_are_refused() -> None:
    with pytest.raises(Exception, match="entries but the sample"):
        _model(ws.IPW).fit(vce="cluster", clusters=np.ones(7))


def test_resampling_vce_forms_are_refused() -> None:
    """`bootstrap`/`jackknife` need resampling; reporting an influence-function error under those
    labels would be a fabricated number, not an approximation."""

    for form in ("bootstrap", "jackknife"):
        with pytest.raises(UnsupportedError, match="not implemented"):
            _model(ws.IPW).fit(vce=form)


#: StataNow 19.5, `teffects ipw (y) (tr x1 x2), atet [vce(cluster g)]`.
STATA_ATET_DEFAULT = 0.1080766172
STATA_ATET_CLUSTER = 0.1000445874


def test_the_atet_estimand_clusters_too() -> None:
    """The variance path is shared by both estimands, so `atet` must cluster as well.

    MEASURED: `atet` default 0.1080766172, `atet vce(cluster g)` 0.1000445874.
    """

    frame = _frame()
    model = ws.IPW.from_variables(
        "y", "tr", frame, covariates=["x1", "x2"], estimand="atet"
    )
    assert float(model.fit().std_err) == pytest.approx(STATA_ATET_DEFAULT, rel=1e-9)
    assert float(model.fit(vce="cluster", clusters=frame["g"]).std_err) == pytest.approx(
        STATA_ATET_CLUSTER, rel=1e-9
    )
