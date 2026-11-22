"""`frontier`'s `vce(robust)` and `vce(cluster)` — the audit's last missing command in that row.

`frontier` is a STANDALONE class ([Frontier, object]) in nonlinear.py, so it does not inherit any ML
base and needed its own per-observation score.

FACTORS, measured by rebuilding the sandwich at Stata's own e(b). error.md #39 records that every
command measured so far has had DIFFERENT factors, so these were not copied from tobit:

    robust   n/(n-1)
    cluster  G/(G-1) ALONE     (G/(G-1)*n/(n-1) is 0.12% off; CR1 is 0.5% off)

Reference values from live StataNow 19.5 on the seeded 400-observation half-normal DGP. Stata prints
parameters as [x1, x2, _cons, /lnsig2v, /lnsig2u]; this package reports [Intercept, x1, x2, ...], so
the assertions are BY NAME rather than by position -- comparing positionally would silently compare
the intercept against x1.
"""

import pathlib
import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.estimators.nonlinear import (
    frontier_loglike,
    frontier_loglike_obs,
)

STATA_OIM = {
    "x1": 0.0322906,
    "x2": 0.0341046,
    "Intercept": 0.0864898,
    "/lnsig2v": 0.2375456,
    "/lnsig2u": 0.2481627,
}
STATA_ROBUST = {
    "x1": 0.0298005,
    "x2": 0.0345728,
    "Intercept": 0.1063992,
    "/lnsig2v": 0.27592,
    "/lnsig2u": 0.3133088,
}
STATA_CLUSTER = {
    "x1": 0.0404621,
    "x2": 0.0249634,
    "Intercept": 0.0780811,
    "/lnsig2v": 0.2102185,
    "/lnsig2u": 0.1891162,
}


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    """The seeded half-normal frontier DGP the reference values were captured from."""

    rng = np.random.default_rng(20261122)
    n = 400
    rows = []
    for index in range(n):
        x1 = rng.normal()
        x2 = rng.normal()
        v = rng.normal(scale=0.5)
        u = abs(rng.normal(scale=0.8))
        rows.append(
            {
                "y": 1.0 + 0.6 * x1 + 0.4 * x2 + v - u,
                "x1": x1,
                "x2": x2,
                "g": (index % 10) + 1,
            }
        )
    return pd.DataFrame(rows)


def _errors(fitted) -> dict[str, float]:
    values = np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))
    return {str(name): float(values[i]) for i, name in enumerate(fitted.param_names)}


# ---------------------------------------------------------------- the three VCEs
def test_oim_matches_stata(frame) -> None:
    errors = _errors(ws.Frontier.from_formula("y ~ x1 + x2", frame).fit())
    for name, target in STATA_OIM.items():
        assert errors[name] == pytest.approx(target, rel=2e-6), name


def test_robust_matches_stata(frame) -> None:
    errors = _errors(ws.Frontier.from_formula("y ~ x1 + x2", frame).fit(cov_type="robust"))
    for name, target in STATA_ROBUST.items():
        assert errors[name] == pytest.approx(target, rel=2e-6), name


def test_cluster_matches_stata(frame) -> None:
    errors = _errors(
        ws.Frontier.from_formula("y ~ x1 + x2", frame).fit(
            cov_type="cluster", cov_kwds={"groups": frame["g"].to_numpy()}
        )
    )
    for name, target in STATA_CLUSTER.items():
        assert errors[name] == pytest.approx(target, rel=2e-6), name


def test_the_three_vces_differ(frame) -> None:
    """A skipped branch would return identical numbers for all three."""

    plain = _errors(ws.Frontier.from_formula("y ~ x1 + x2", frame).fit())["x1"]
    robust = _errors(ws.Frontier.from_formula("y ~ x1 + x2", frame).fit(cov_type="robust"))["x1"]
    cluster = _errors(
        ws.Frontier.from_formula("y ~ x1 + x2", frame).fit(
            cov_type="cluster", cov_kwds={"groups": frame["g"].to_numpy()}
        )
    )["x1"]
    assert len({round(plain, 7), round(robust, 7), round(cluster, 7)}) == 3


def test_the_point_estimates_do_not_depend_on_the_vce(frame) -> None:
    plain = ws.Frontier.from_formula("y ~ x1 + x2", frame).fit()
    robust = ws.Frontier.from_formula("y ~ x1 + x2", frame).fit(cov_type="robust")
    np.testing.assert_allclose(
        np.asarray(plain.params, dtype=float),
        np.asarray(robust.params, dtype=float),
        rtol=1e-8,
    )


# ---------------------------------------------------------------- the per-row likelihood
def test_the_row_likelihood_sums_to_the_total(frame) -> None:
    """The robust sandwich is built on these rows, so they must not drift from the objective."""

    y = frame["y"].to_numpy(dtype=float)
    design = np.column_stack(
        [frame["x1"].to_numpy(dtype=float), frame["x2"].to_numpy(dtype=float), np.ones(len(frame))]
    )
    theta = np.array([0.5934865, 0.3733059, 1.036556, -1.501246, -0.36625])
    rows = frontier_loglike_obs(theta, y, design)
    total = frontier_loglike(theta, y, design)
    assert float(rows.sum()) == pytest.approx(total, rel=1e-10, abs=1e-10)
    assert rows.shape == (len(frame),)


# ---------------------------------------------------------------- refusals
def test_an_unknown_cov_type_is_refused(frame) -> None:
    # `opg` used to stand in here as the "unsupported" example; it is supported now, so this uses a
    # token Stata's frontier itself does not offer either.
    with pytest.raises(ValueError, match="robust"):
        ws.Frontier.from_formula("y ~ x1 + x2", frame).fit(cov_type="bootstrap")


def test_cluster_without_groups_explains_what_to_pass(frame) -> None:
    with pytest.raises(ws.ConsistencyError, match="groups"):
        ws.Frontier.from_formula("y ~ x1 + x2", frame).fit(cov_type="cluster")


def test_cluster_with_the_wrong_group_length_is_refused(frame) -> None:
    with pytest.raises(ws.ConsistencyError, match="entries"):
        ws.Frontier.from_formula("y ~ x1 + x2", frame).fit(
            cov_type="cluster", cov_kwds={"groups": np.arange(3)}
        )


def test_a_single_cluster_does_not_divide_by_zero(frame) -> None:
    fitted = ws.Frontier.from_formula("y ~ x1 + x2", frame).fit(
        cov_type="cluster", cov_kwds={"groups": np.zeros(len(frame), dtype=int)}
    )
    errors = _errors(fitted)
    assert all(np.isfinite(value) for value in errors.values())
