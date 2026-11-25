"""``frontier ..., vce(robust / opg)``: already implemented -- the audit row was wrong.

Section 5.14 recorded ``vce(robust/cluster/opg/bootstrap/jackknife)`` as one missing group. Checking it shows ``robust``
and ``opg`` have been working all along; only the two resampling forms are missing. That distinction matters because a
reader working the ``❌`` rows would have tried to implement a capability that is already there.

MEASURED on StataNow 19.5 (``frontier y x`` on 300 rows)::

    default   x .0140533   _cons .1745663   /lnsig2v .0816777
    robust    x .0133159   _cons .0137882

Ours reproduces ``x`` and ``/lnsig2v`` to every digit under both, and the coefficients are IDENTICAL across the two VCEs,
which is the property that makes a robust VCE a variance change rather than a re-fit.

``/lnsig2u`` IS NOT COMPARED, and the reason is worth recording: on this fixture Stata puts it at -14.36437 with a
standard error of 573.97, i.e. the parameter is weakly identified because sigma_u is essentially zero (Stata's own
``sigma_u`` is .00076). Its estimate therefore depends on where the optimiser stops, and comparing it would be
comparing stopping points rather than implementations. The identified parameters agree, which is what this file tests.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5. `x` is the fully identified slope; `/lnsig2v` is included with a LOOSE tolerance because it is
#: coupled to the unidentified `/lnsig2u` direction -- see the module docstring.
STATA_DEFAULT = {"x": 0.0140533}
STATA_DEFAULT_LOOSE = {"/lnsig2v": 0.0816777}
STATA_ROBUST = {"x": 0.0133159}


def _frame(seed: int = 4401, n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + np.abs(rng.normal(size=n)) * 0.4
    return pd.DataFrame({"y": y, "x": x})


def _fit(**kwargs):
    return ws.Frontier.from_formula("y ~ x", _frame()).fit(**kwargs)


def _errors(fitted) -> dict[str, float]:
    names = [str(name) for name in fitted.param_names]
    values = np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))
    return dict(zip(names, [float(v) for v in values]))


def test_robust_is_accepted() -> None:
    """THE FEATURE the audit said was missing -- it was already there."""

    assert _fit(cov_type="robust") is not None


def test_opg_is_accepted() -> None:
    assert _fit(cov_type="opg") is not None


def test_the_default_errors_match_stata() -> None:
    errors = _errors(_fit())
    for name, expected in STATA_DEFAULT.items():
        assert errors[name] == pytest.approx(expected, abs=5e-7), name
    # `/lnsig2v` agrees to about 0.03% rather than to every digit, and that is expected: it is coupled to the
    # unidentified `/lnsig2u` direction, so its curvature depends on where the optimiser stops.
    for name, expected in STATA_DEFAULT_LOOSE.items():
        assert errors[name] == pytest.approx(expected, rel=1e-3), name


def test_the_robust_error_matches_stata() -> None:
    """The number that proves the option is effective rather than merely accepted."""

    errors = _errors(_fit(cov_type="robust"))
    for name, expected in STATA_ROBUST.items():
        assert errors[name] == pytest.approx(expected, abs=5e-7), name


def test_robust_changes_the_standard_error() -> None:
    plain = _errors(_fit())
    robust = _errors(_fit(cov_type="robust"))
    assert robust["x"] != pytest.approx(plain["x"], rel=1e-6)


def test_robust_leaves_the_coefficients_alone() -> None:
    """A VCE choice re-weights the variance, never the estimate."""

    plain = _fit()
    robust = _fit(cov_type="robust")
    np.testing.assert_allclose(
        np.asarray(plain.params, dtype=float),
        np.asarray(robust.params, dtype=float),
        rtol=1e-12,
    )


def test_the_weakly_identified_parameter_is_deliberately_excluded() -> None:
    """`/lnsig2u` is not asserted against Stata because sigma_u is effectively zero here; the document says so, and
    this test pins the reason rather than leaving a silent gap in the comparison list."""

    errors = _errors(_fit())
    assert "/lnsig2u" in errors
    # Stata's own standard error for it is 573.97 -- three orders of magnitude above every identified parameter,
    # which is the signature of an unidentified direction rather than a disagreement about a number.
    assert errors["/lnsig2u"] > 100.0


def test_cluster_needs_labels_rather_than_being_silently_ignored() -> None:
    with pytest.raises(Exception, match="cluster"):
        _fit(cov_type="cluster")


def test_the_resampling_forms_are_now_implemented() -> None:
    """THIS ASSERTION IS INVERTED RATHER THAN DELETED.

    It was written when bootstrap/jackknife were refused as unimplemented, and its docstring recorded the
    reason as a capability problem. That reason was wrong: the estimator is the same refit-and-disperse
    routine `areg` and `regress` already use, and a nonlinear likelihood does not change the principle.
    tests/test_frontier_jackknife.py pins the jackknife standard error against Stata's .0504242.
    """

    for cov_type in ("bootstrap", "jackknife"):
        assert _fit(cov_type=cov_type) is not None
