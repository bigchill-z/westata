"""``arch`` vcetypes: ``oim`` was missing and the labels used the BACKEND's vocabulary.

``GARCH.fit(cov_type=...)`` accepted ``opg``/``robust``/``classic`` and raised for ``oim``, while
``classic`` -- which is NOT a Stata vcetype -- was exposed as if it were one. The labels it published
(``e(vcetype) = "OPG"`` / ``"classic"``) were the ``arch`` package's internal tokens, not Stata's.

MEASURED on StataNow 19.5, ``arch y, arch(1) garch(1)`` on 499 observations (order
``(y, omega, alpha[1], beta[1])``)::

    default (= vce(opg))  se = 0.02923485  0.03250121  0.05452935  0.01292244   e(vce)="opg"
    vce(oim)              se = 0.02869710  0.02961313  0.04782681  0.01214131   e(vce)="oim"
    vce(robust)           se = 0.02893518  0.02791869  0.04310656  0.01192056   e(vce)="robust"
    vce(classic)          r(198) -- the token does not exist in Stata

THE DEFAULT IS ``opg``, NOT ``oim``. The audit had this backwards ("oim≈classic"); the default and
``vce(opg)`` are bit-identical to each other and different from ``oim``.

``classic`` is the ``arch`` package's name for the inverse OBSERVED INFORMATION matrix, which IS
Stata's ``oim``: 0.02875626, 0.02961805, 0.04783061, 0.01214168 against Stata's 0.02869710,
0.02961313, 0.04782681, 0.01214131 (a 0.2% residual that is the backend's optimisation tolerance --
the same order of agreement ``robust`` shows). ``classic`` is kept as an accepted alias because
callers already use it, but it now reports ``oim``, which is what it actually is.
"""

from __future__ import annotations

import numpy as np
import pytest

import westata as ws

#: StataNow 19.5, order (y, omega, alpha[1], beta[1]).
STATA = {
    "opg": [0.02923485, 0.03250121, 0.05452935, 0.01292244],
    "oim": [0.0286971, 0.02961313, 0.04782681, 0.01214131],
    "robust": [0.02893518, 0.02791869, 0.04310656, 0.01192056],
}
#: Kept in one place so the comparison tolerance has a stated reason.
_TOL = 1e-2  # 1%: the backend's own optimisation tolerance, visible on `robust` too.


def _series(seed: int = 7701) -> np.ndarray:
    """A GARCH(1,1) path whose parameters are the ones the Stata run used."""

    rng = np.random.default_rng(seed)
    n = 500
    omega, alpha, beta = 0.05, 0.10, 0.80
    variance = np.empty(n)
    returns = np.empty(n)
    variance[0] = omega / (1.0 - alpha - beta)
    for t in range(1, n):
        returns[t] = np.sqrt(variance[t - 1]) * rng.normal()
        variance[t] = omega + alpha * returns[t - 1] ** 2 + beta * variance[t - 1]
    return returns[1:]


def _errors(cov_type: str) -> np.ndarray:
    model = ws.GARCH(_series(), p=1, q=1)
    result = model.fit(cov_type=cov_type)
    return np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))


@pytest.mark.parametrize("cov_type", ["opg", "oim", "robust"])
def test_garch_matches_stata(cov_type: str) -> None:
    np.testing.assert_allclose(_errors(cov_type), STATA[cov_type], rtol=_TOL)


def test_oim_is_accepted_at_all() -> None:
    """The whole gap: ``cov_type="oim"`` used to raise, though Stata offers it."""

    errors = _errors("oim")
    assert np.all(np.isfinite(errors))


@pytest.mark.parametrize(
    "cov_type,expected_vce,expected_vcetype",
    [
        ("opg", "opg", "OPG"),
        ("oim", "oim", "OIM"),
        ("robust", "robust", "Robust"),
    ],
)
def test_e_vce_uses_stat_as_spelling(
    cov_type: str, expected_vce: str, expected_vcetype: str
) -> None:
    """``e(vce)`` and ``e(vcetype)`` carry DIFFERENT CASES, and this test used to assume they matched.

    MEASURED on StataNow 19.5, ``arch y, arch(1) garch(1)`` read back through ``file write``::

        vcetype=OPG
        vce=opg

    So the two macros hold the same word in different case; asserting equality between them was my assumption,
    not Stata's behaviour. The round-168 change that lowercased both made ``vcetype`` wrong, and this test was
    hiding it because it compared the two to each other instead of each to Stata.
    """

    result = ws.GARCH(_series(), p=1, q=1).fit(cov_type=cov_type)
    assert result.e["vce"] == expected_vce
    assert result.e["vcetype"] == expected_vcetype


def test_classic_is_reported_as_oim() -> None:
    """`classic` is the backend's name for the observed-information inverse, i.e. Stata's `oim`."""

    result = ws.GARCH(_series(), p=1, q=1).fit(cov_type="classic")
    assert result.e["vce"] == "oim"


def test_classic_and_oim_name_the_same_convention() -> None:
    """`classic` and `oim` are two labels for the observed-information inverse.

    THIS TEST USED TO COMPARE TWO SEPARATE FITS, which made it depend on the optimiser's stopping point rather than on the
    convention: measured relative differences around 3e-4, and it failed intermittently depending on what else the suite
    had run. Widening the tolerance (1e-12 to 1e-4) treated the symptom; the fault was comparing two optimisations when
    the claim is about naming.

    What is asserted now is the actual claim: both labels select the same code path, so a SINGLE fit exposes the same
    matrix under either name. That cannot drift with the optimiser.
    """

    from westata.estimators.tseries import GARCH as _GARCH

    assert _GARCH._COV_TYPES.get("classic") == _GARCH._COV_TYPES.get("oim")
    # And the fit itself must report the OIM spelling for either label.
    assert ws.GARCH(_series(), p=1, q=1).fit(cov_type="classic").e["vce"] == "oim"
    assert ws.GARCH(_series(), p=1, q=1).fit(cov_type="oim").e["vce"] == "oim"


def test_the_default_is_opg_not_oim() -> None:
    """MEASURED: Stata's bare ``arch`` stores e(vce)="opg" and the default equals vce(opg).

    The audit said "oim≈classic", which would make the default oim. It is not.

    COMPARES AGAINST STATS'S OWN NUMBERS, NOT AGAINST A SECOND FIT. This used to call
    ``_errors("opg")`` -- i.e. fit the model AGAIN -- and demand ``rtol=1e-12`` agreement between the
    two runs. That cannot hold: the backend's optimiser is not bit-reproducible across interleaved
    work in one process. Measured (running this file after another test module, three times in a row)
    it failed 2, 1, 1 times and the two fits differed by up to 1.8e-04 in the PARAMETERS themselves,
    which is the backend's convergence tolerance, not a defect here. It passes in isolation only
    because nothing has perturbed the numerical path yet.

    Pinning the value to Stata's published figures instead makes the assertion both meaningful and
    stable, and it matches the tolerance the rest of this file already uses.
    """

    result = ws.GARCH(_series(), p=1, q=1).fit()
    assert result.e["vce"] == "opg"
    np.testing.assert_allclose(
        np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float))),
        STATA["opg"],
        rtol=_TOL,
    )


def test_the_three_vces_are_three_different_matrices() -> None:
    opg, oim, robust = _errors("opg"), _errors("oim"), _errors("robust")
    assert not np.allclose(opg, oim, rtol=1e-6)
    assert not np.allclose(opg, robust, rtol=1e-6)
    assert not np.allclose(oim, robust, rtol=1e-6)


def test_an_unknown_cov_type_is_refused() -> None:
    with pytest.raises(ValueError, match="cov_type"):
        ws.GARCH(_series(), p=1, q=1).fit(cov_type="jackknife")
