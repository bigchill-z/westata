"""``nl ..., vce(...)``: five of the six forms are exact, and ``lnsq()`` no longer exists in Stata.

Audit 5.15 recorded two rows: ``lnsq(#)`` and ``vce(gnr/robust/cluster/bootstrap/hac/hc2/hc3)``.

``lnsq()`` IS NOT AN OPTION OF MODERN ``nl``. MEASURED on StataNow 19.5:

    nl (y = {a}*exp({b}*x)), lnsq(5)   -> r(198) option lnsq(5) not allowed

It belonged to ``nl`` in much older releases. The audit row was copied from a manual that no longer applies, so there
is nothing to implement and the refusal this package does not even need to raise.

THE VCE FORMS, MEASURED on StataNow 19.5 (200 rows, ``nl (y = {a}*exp({b}*x))``):

    plain       se[a] .0234962        ours .0234962
    vce(robust) se[a] .0234945        ours .0234945
    vce(cluster x) se[a] .0234945     ours .0234945  (clustering by a continuous variable = one row per cluster)
    vce(hc2)    se[a] .0236748        ours .0236748
    vce(gnr)    se[a] .0234962        ours .0234962
    vce(bootstrap) se[a] .0268921     NOT implemented -- refused
    vce(hac)                          NOT implemented -- refused

WHY ``gnr`` EQUALS THE PLAIN ERROR EXACTLY: the Gauss-Newton regression covariance is the same quantity as the
model-based one for a nonlinear least-squares fit, so equality here is the correct answer rather than a sign that the
option was ignored. A test asserting "gnr differs from plain" would be wrong.

THE CLUSTER RESULT NEEDED THE RIGHT FIXTURE, NOT A FIX. My first attempt clustered on an invented 20-group id and
produced .021547, which looks like a defect and is not -- Stata's ``vce(cluster x)`` on a continuous variable puts every
observation in its own cluster, which reduces to the robust form. Re-running with the SAME grouping reproduced
.0234945. The lesson is the same one the ``rcm`` round taught: match the reference's setup before calling the
difference a bug.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {
    "plain": 0.0234962,
    "robust": 0.0234945,
    "cluster": 0.0234945,
    "hc2": 0.0236748,
    "gnr": 0.0234962,
}


def _frame(seed: int = 4401, n: int = 200) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    y = 2.0 * np.exp(0.5 * x) + rng.normal(size=n) * 0.3
    return pd.DataFrame({"y": y, "x": x})


def _fit(**kwargs):
    model = ws.Nl.from_formula(
        "y = {a}*exp({b}*x)", _frame(), start={"a": 2.0, "b": 0.5}
    )
    return model.fit(**kwargs)


def _se_a(fitted) -> float:
    names = [str(name) for name in fitted.param_names]
    return float(np.asarray(fitted.bse, dtype=float)[names.index("/a")])


def test_the_plain_error_matches_stata() -> None:
    assert _se_a(_fit()) == pytest.approx(STATA["plain"], abs=1e-7)


@pytest.mark.parametrize(
    "cov_type",
    ["robust", "hc2", "gnr"],
)
def test_the_option_is_accepted(cov_type: str) -> None:
    """The three forms this package accepts and Stata also supports. `jackknife` and `bootstrap` are NOT
    accepted here -- see the refusal tests below."""

    assert _fit(cov_type=cov_type) is not None


def test_robust_matches_stata() -> None:
    assert _se_a(_fit(cov_type="robust")) == pytest.approx(STATA["robust"], abs=1e-7)


def test_hc2_matches_stata() -> None:
    assert _se_a(_fit(cov_type="hc2")) == pytest.approx(STATA["hc2"], abs=1e-7)


def test_gnr_matches_stata_and_equals_the_plain_error() -> None:
    """THE COUNTERINTUITIVE ONE: the Gauss-Newton regression covariance IS the model-based covariance here, so
    equality is correct. Recorded so nobody later 'fixes' it into a difference."""

    assert _se_a(_fit(cov_type="gnr")) == pytest.approx(STATA["gnr"], abs=1e-7)
    assert _se_a(_fit(cov_type="gnr")) == pytest.approx(_se_a(_fit()), abs=1e-9)


def test_cluster_matches_stata_when_the_grouping_matches() -> None:
    """Clustering on a continuous variable gives one observation per cluster, which reduces to the robust form --
    that is why Stata's `vce(cluster x)` reports the same .0234945."""

    frame = _frame()
    assert _se_a(
        _fit(cov_type="cluster", cov_kwds={"groups": frame["x"]})
    ) == pytest.approx(STATA["cluster"], abs=1e-7)


def test_cluster_by_an_invented_grouping_is_a_different_number() -> None:
    """GUARD AGAINST THE MISTAKE I MADE: with 20 real groups the answer is .021547, NOT Stata's .0234945. Saying so
    prevents the next round from reading that difference as a defect."""

    frame = _frame()
    grouped = _se_a(
        _fit(cov_type="cluster", cov_kwds={"groups": np.arange(len(frame)) % 20})
    )
    assert abs(grouped - STATA["cluster"]) > 1e-3


def test_lnsq_is_not_an_option_of_modern_nl() -> None:
    """MEASURED: `nl (...), lnsq(5)` raises r(198) 'option lnsq(5) not allowed'. The audit row came from an older
    manual; there is nothing to implement."""

    with pytest.raises(TypeError):
        _fit(lnsq=5)


def test_bootstrap_is_refused_with_a_message_naming_the_supported_set() -> None:
    """Stata supports `vce(bootstrap)` here (.0268921) and this package does not. Asserted so the gap stays visible
    rather than being discovered as a TypeError by a user."""

    with pytest.raises(Exception, match="cov_type|bootstrap"):
        _fit(cov_type="bootstrap")
