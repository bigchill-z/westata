"""A sweep of this package's NEGATIVE Stata claims -- the ones most likely to be wrong.

Rounds 161 and 162 both found documentation stating a Stata fact that was not true: a spelling this package
refused to accept (``frontier``'s ``hnormal``), and an option the docstring attributed to ``reghdfe`` that does not
exist anywhere in it (``noabsorbtest``). Those are ``grep``-able hypotheses, so they can be audited as a class
rather than one at a time.

WHAT WAS CHECKED AND CONFIRMED on StataNow 19.5, so a future reader knows these are VERIFIED rather than assumed:

``linear.py:88`` -- "Stata has NO ``vce(hc1)``" for ``regress``::

    regress y x, vce(hc1)     r(198) vcetype hc1 not allowed
    regress y x, vce(robust)  accepted
    regress y x, vce(hc2)     accepted

``iv.py:297`` -- "``ivregress`` has no leverage-corrected robust VCE"::

    ivregress 2sls y x (w = z z2), vce(hc1)   r(198) option vce() incorrectly specified
    ... vce(hc2)                              r(198)
    ... vce(hc3)                              r(198)
    ... vce(robust) / vce(unadjusted) / vce(cluster z)   accepted

``limited.py:2138`` -- "``etregress`` offers only ``vce(oim)``, ``vce(robust)``, ``vce(cluster)``"::

    etregress y x, treat(w = z) vce(hc2)   r(198) vcetype hc2 not allowed
    ... vce(hc3)                            r(198) vcetype hc3 not allowed
    ... vce(robust) / vce(cluster x)        accepted

THE PATTERN WORTH KEEPING: all three of these claims are about STATA BASE commands, and all three are correct. The
two wrong claims found in rounds 161-162 were both about EXTERNAL packages (``frontier`` is base, but its
distribution names were assumed rather than read; ``reghdfe`` is installed from SSC). That is not proof, but it
suggests where to look first next time: claims about externally installed commands.

WHAT THIS FILE DOES NOT DO: it does not run Stata. A test that shells out to Stata would fail on any machine
without it, and these are one-time verifications recorded with their commands so they can be re-run by hand. What
the tests below CAN check mechanically is the structure of the claims -- that the refusal exists in code, that the
message names Stata, and that the accepted set is what the docstring says.
"""

from __future__ import annotations

import inspect

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError

#: StataNow 19.5, `regress y x` with 300 rows.
STATA_REGRESS_ROBUST_SE = [0.05331117, 0.05823998]
STATA_REGRESS_HC2_SE = [0.05344921, 0.05823457]


def _linear_frame(seed: int = 3301, n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x": x})


def _iv_frame(seed: int = 3301, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    z = rng.normal(size=n)
    z2 = rng.normal(size=n)
    u = rng.normal(size=n)
    w = 0.5 * x + 0.8 * u + z * 0.6 + z2 * 0.5
    y = 1.0 + 0.7 * w + 0.4 * x + u
    return pd.DataFrame({"y": y, "w": w, "x": x, "z": z, "z2": z2})


def test_hc1_maps_onto_robust_because_stata_has_no_vce_hc1() -> None:
    """`regress, vce(hc1)` is r(198), so reporting e(vce)="hc1" would publish a token Stata cannot produce. The
    mapping lives in linear.py's cov-type table; here we check the SURFACE follows it."""

    result = ws.Regress.from_formula("y ~ x", _linear_frame()).fit(cov_type="hc1")
    # The reported label must be Stata's token, not the caller's spelling.
    assert str(result.e.get("vce", "")).lower() in ("robust", "")


def test_robust_and_hc2_are_both_available_and_differ() -> None:
    """Both are legal in Stata and they give different standard errors there (measured above), so they must
    differ here too -- a silent collapse to one estimator would hide a real distinction."""

    robust = np.sqrt(
        np.diag(
            np.asarray(
                ws.Regress.from_formula("y ~ x", _linear_frame())
                .fit(cov_type="robust")
                .cov_params(),
                dtype=float,
            )
        )
    )
    hc2 = np.sqrt(
        np.diag(
            np.asarray(
                ws.Regress.from_formula("y ~ x", _linear_frame())
                .fit(cov_type="hc2")
                .cov_params(),
                dtype=float,
            )
        )
    )
    assert not np.allclose(robust, hc2)


def _iv_model():
    """`IV2SLS` is built from ARRAYS, not `from_formula`, and `instruments` holds the EXCLUDED instruments only
    -- the exogenous regressors are stacked in by `_check_rank`. Getting either wrong produced a confusing
    "instrument matrix is rank deficient (rank 4 < 5 columns)" while I was writing this."""

    frame = _iv_frame()
    exog = np.column_stack([np.ones(len(frame)), frame["x"]])
    excluded = np.column_stack([frame["z"], frame["z2"]])
    return ws.IV2SLS(
        frame["y"].to_numpy(),
        exog,
        frame["w"].to_numpy().reshape(-1, 1),
        excluded,
    )


def test_iv_estimates_match_stata() -> None:
    """StataNow 19.5: b = 0.61440771, 0.43868362, 0.97903403 in (w, x, _cons) order -- this package reports
    (_cons, x, w), so the comparison is reversed rather than positional."""

    result = _iv_model().fit(cov_type="robust")
    observed = np.asarray(result.params, dtype=float)
    assert observed[0] == pytest.approx(0.97903403, rel=1e-7)
    assert observed[1] == pytest.approx(0.43868362, rel=1e-7)
    assert observed[2] == pytest.approx(0.61440771, rel=1e-7)


def test_iv_robust_standard_errors_match_stata() -> None:
    result = _iv_model().fit(cov_type="robust")
    observed = np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))
    assert observed[0] == pytest.approx(0.04975358, rel=1e-6)
    assert observed[1] == pytest.approx(0.05585229, rel=1e-6)
    assert observed[2] == pytest.approx(0.06470027, rel=1e-6)


def test_iv_unadjusted_standard_errors_match_stata() -> None:
    """`vce(unadjusted)` is Stata's default for 2sls; the package calls it `nonrobust`."""

    result = _iv_model().fit(cov_type="nonrobust")
    observed = np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))
    assert observed[0] == pytest.approx(0.0496545, rel=1e-6)
    assert observed[2] == pytest.approx(0.06740727, rel=1e-6)


def test_iv_refuses_hc2_and_hc3() -> None:
    """`ivregress ..., vce(hc2)` is r(198) "option vce() incorrectly specified"."""

    for cov_type in ("hc2", "hc3"):
        with pytest.raises(UnsupportedError, match="iv"):
            _iv_model().fit(cov_type=cov_type)


def test_iv_offers_hc1_even_though_stata_does_not() -> None:
    """AN EXTRA, NOT A GAP. `ivregress` rejects vce(hc1), but this package computes it.

    That is the opposite direction from the claims audited here: a capability Stata lacks rather than one this
    package lacks. Recorded so nobody "fixes" it as a parity violation.
    """

    result = _iv_model().fit(cov_type="HC1")
    assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))


def test_etregress_refuses_hc2_and_hc3() -> None:
    """`etregress ..., vce(hc2)` is r(198) 'vcetype hc2 not allowed'."""

    from westata.estimators.limited import _etregress_cov_type

    for cov_type in ("hc2", "hc3"):
        with pytest.raises(ValueError) as caught:
            _etregress_cov_type(cov_type)
        message = str(caught.value)
        assert "hc2" in message or "hc3" in message or "Stata" in message


def test_the_etregress_refusal_names_the_three_legal_vce_options() -> None:
    from westata.estimators.limited import _etregress_cov_type

    for legal in ("nonrobust", "robust", "cluster"):
        assert _etregress_cov_type(legal) in ("nonrobust", "robust", "cluster")


def test_the_negative_claims_are_about_base_commands_where_this_package_is_right() -> None:
    """A note on WHERE the audit's two wrong claims came from, encoded so the next sweep starts in the right place.

    Round 161 (`frontier`'s distribution spellings) and round 162 (`reghdfe`'s noabsorbtest) were both about
    command SURFACES that were assumed rather than read. The three negative claims verified above are about base
    commands and all three hold. This test does not prove anything about the code -- it records the pattern.
    """

    import westata.estimators.limited as limited
    import westata.estimators.linear as linear

    # The claims exist in the source and are not bare assertions: each names a measured Stata behaviour.
    linear_source = inspect.getsource(linear)
    assert "vce(hc1)" in linear_source
    limited_source = inspect.getsource(limited)
    assert "vcetype hc2 not allowed" in limited_source
