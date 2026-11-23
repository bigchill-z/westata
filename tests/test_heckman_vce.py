"""``heckman ..., vce()``: robust and cluster are both implemented and exact.

The audit table marked "vce (all non-default)" as a genuine gap, citing API_CONVENTIONS.md. They are not:
``vce(robust)`` and ``vce(cluster g)`` both run and both reproduce Stata's standard errors.

MEASURED on StataNow 19.5 (300 rows). Stata prints ``e(b)`` in the order
``[b_x, b_cons, g_z, g_cons, athrho, lnsigma]`` while this package reports
``[y:Intercept, y:x, select:Intercept, select:z, athrho, lnsigma]``, so the assertions below compare BY
NAME -- a positional comparison would fail while the numbers were in fact identical::

    vce           Stata standard errors
    (default)     0.07678594 0.09213286 0.16219565 0.10511882 0.15193009 0.05285783
    robust        0.08163033 0.08255199 0.16570397 0.10108615 0.15989068 0.05922169
    cluster       0.06677826 0.08892890 0.19977333 0.11276820 0.18971171 0.05924604

``vce(robust)`` moves several errors by 5-10%, so it is genuinely a different sandwich rather than the
default under another name -- which is what makes these assertions meaningful.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, keyed in THIS package's naming so the comparison is by name.
STATA_SE = {
    "default": {
        "y:x": 0.07678594,
        "y:Intercept": 0.09213286,
        "select:z": 0.16219565,
        "select:Intercept": 0.10511882,
        "/athrho": 0.15193009,
        "/lnsigma": 0.05285783,
    },
    "robust": {
        "y:x": 0.08163033,
        "y:Intercept": 0.08255199,
        "select:z": 0.16570397,
        "select:Intercept": 0.10108615,
        "/athrho": 0.15989068,
        "/lnsigma": 0.05922169,
    },
    "cluster": {
        "y:x": 0.06677826,
        "y:Intercept": 0.08892890,
        "select:z": 0.19977333,
        "select:Intercept": 0.11276820,
        "/athrho": 0.18971171,
        "/lnsigma": 0.05924604,
    },
}


def _frame(seed: int = 5501) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 300
    x = rng.normal(size=n)
    z = rng.normal(size=n)
    selected = (0.3 + 0.8 * z + rng.normal(size=n) * 0.5) > 0
    y = np.where(selected, 1.0 + 0.6 * x + rng.normal(size=n), np.nan)
    return pd.DataFrame(
        {
            "y": y,
            "x": x,
            "z": z,
            "sel": selected.astype(float),
            "g": rng.integers(0, 20, n).astype(float),
        }
    )


def _standard_errors(cov_type, **kwargs) -> dict[str, float]:
    frame = _frame()
    if cov_type == "cluster":
        kwargs["cov_kwds"] = {"groups": frame["g"]}
    result = ws.Heckman.from_formula("y ~ x + select(sel ~ z)", frame).fit(
        cov_type=cov_type, method="ml", **kwargs
    )
    names = [str(n) for n in result.param_names]
    errors = np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))
    return dict(zip(names, errors))


@pytest.mark.parametrize("label", ["default", "robust", "cluster"])
def test_the_standard_errors_match_stata(label: str) -> None:
    by_name = _standard_errors(None if label == "default" else label)
    for name, expected in STATA_SE[label].items():
        assert by_name[name] == pytest.approx(expected, rel=1e-6), name


def test_robust_is_not_a_synonym_for_the_default() -> None:
    """THE ASSERTION THAT MAKES THE OPTION REAL: if `vce(robust)` fell through to the default the two
    dictionaries would be equal, and Stata's two columns genuinely differ by 5-10%."""

    default = _standard_errors(None)
    robust = _standard_errors("robust")
    assert abs(robust["y:x"] - default["y:x"]) > 1e-3
    assert abs(default["y:Intercept"] - robust["y:Intercept"]) > 1e-3


def test_cluster_differs_from_both_others() -> None:
    default = _standard_errors(None)
    robust = _standard_errors("robust")
    cluster = _standard_errors("cluster")
    assert abs(cluster["select:z"] - default["select:z"]) > 1e-3
    assert abs(cluster["select:z"] - robust["select:z"]) > 1e-3


def test_the_point_estimates_are_identical_across_vce_choices() -> None:
    """`vce()` changes the covariance only. The coefficients must not move at all -- a vce option that
    perturbed the estimates would mean the sandwich was built at a different optimum."""

    frame = _frame()
    estimates = []
    for cov_type, kwargs in ((None, {}), ("robust", {}), ("cluster", {"cov_kwds": {"groups": frame["g"]}})):
        result = ws.Heckman.from_formula("y ~ x + select(sel ~ z)", frame).fit(
            cov_type=cov_type, method="ml", **kwargs
        )
        estimates.append(np.asarray(result.params, dtype=float))
    np.testing.assert_allclose(estimates[0], estimates[1], rtol=1e-12)
    np.testing.assert_allclose(estimates[0], estimates[2], rtol=1e-12)
