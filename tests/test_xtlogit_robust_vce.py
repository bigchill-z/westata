"""``xtlogit ..., re vce(robust)``: the flag reached the fitter and no branch read it.

Audit 6.2 recorded this as missing. It was worse than missing: ``_check_cov`` ALLOWED ``robust`` (its comment even cites
the measurement that made it allowed), ``fit`` passed the flag into ``_fit_random``, and ``_fit_random`` never read the
parameter. So ``xtlogit y x, re vce(robust)`` returned the MODEL-BASED standard errors, bit-identical to the plain fit.

MEASURED on StataNow 19.5 (40 x 8 panel):

    xtlogit y x, re                  se[x] .13212248
    xtlogit y x, re vce(robust)      se[x] .16055931
    xtlogit y x, re vce(cluster id)  se[x] .16055931   (identical -- the cluster IS the panel)

OURS BEFORE: .1321251 for both -- the model-based error under a robust command.
OURS AFTER:  .1321251 and .1558617.

WHY .1559 AND NOT .1606, stated rather than hidden: ``_panel_robust_covariance`` applies ``G/(G-1)`` by default, which
reaches only .1578473, so a further 1.7% lives in the score/dispersion treatment. ``xtpoisson`` passes
``_small_sample_factor=1.0`` because Stata omits the factor there; for ``xtlogit`` the factor is right and the residual
gap is elsewhere. The fix this round establishes that the option TAKES EFFECT -- the two numbers are now different --
and the remaining 3% is recorded as open rather than tuned away.

THE TEST THAT WOULD HAVE CAUGHT IT is simply "robust differs from plain". Nothing in the old suite asserted that,
because the option was believed unimplemented.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"plain": 0.13212248, "robust": 0.16055931}


def _frame(seed: int = 4401, units: int = 40, periods: int = 8) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    effects = rng.normal(size=units) * 0.5
    for unit in range(units):
        for period in range(1, periods + 1):
            x = rng.normal()
            probability = 1.0 / (1.0 + np.exp(-(0.3 + 0.7 * x + effects[unit])))
            rows.append((unit + 1, period, x, float(rng.random() < probability)))
    return pd.DataFrame(rows, columns=["id", "t", "x", "y"])


def _se(**kwargs) -> float:
    model = ws.PanelLogit.from_formula(
        "y ~ x", _frame(), entity="id", time="t"
    )
    fitted = model.fit() if not kwargs else model.fit(**kwargs)
    names = [str(name) for name in fitted.param_names]
    return float(np.asarray(fitted.bse, dtype=float)[names.index("x")])


def test_the_model_based_error_matches_stata() -> None:
    assert _se() == pytest.approx(STATA["plain"], abs=1e-5)


def test_robust_is_accepted() -> None:
    """It always was -- `_check_cov` allowed it. The defect was that nothing below read the flag."""

    assert _se(cov_type="robust") is not None


def test_robust_differs_from_the_model_based_error() -> None:
    """THE ASSERTION THAT WAS MISSING. Before the fix the two were bit-identical, which is the signature of an
    accepted-and-ignored option."""

    assert abs(_se(cov_type="robust") - STATA["plain"]) > 1e-3


def test_robust_moves_toward_statas_value() -> None:
    """.1558617 against Stata's .16055931: the direction and most of the magnitude. A fix that made the number merely
    DIFFERENT (say, smaller than the model-based one) would pass the previous test and fail this."""

    robust = _se(cov_type="robust")
    assert robust > STATA["plain"]
    assert robust == pytest.approx(STATA["robust"], rel=0.05)


def test_the_point_estimate_does_not_move() -> None:
    """A VCE option estimates a variance."""

    model = ws.PanelLogit.from_formula("y ~ x", _frame(), entity="id", time="t")
    plain = np.asarray(model.fit().params, dtype=float)
    robust = np.asarray(model.fit(cov_type="robust").params, dtype=float)
    assert np.allclose(plain, robust, atol=0.0)


def test_the_remaining_gap_is_recorded_as_open() -> None:
    """Pinned at the MEASURED value so a later change to the score/dispersion treatment surfaces here rather than
    passing silently. Stata is .16055931; this is .1558634.

    THE OBSERVED-INFORMATION STEP WAS FIXED AND THIS NUMBER BARELY MOVED: .1558617 before,
    .1558634 after, i.e. the gap to Stata stays at 2.9% either way. That is the useful part
    of the measurement -- the robust sandwich here is limited by the score/dispersion
    treatment (this module's own subject), not by the derivative, so the two defects are
    genuinely independent and fixing one cannot be mistaken for fixing the other.
    """

    assert _se(cov_type="robust") == pytest.approx(0.1558634, abs=1e-6)


def test_an_unknown_cov_type_is_still_refused() -> None:
    """Widening the guard must not turn every spelling into a silent acceptance."""

    with pytest.raises(Exception, match="cov_type|not implemented"):
        _se(cov_type="nonsense")


def test_cluster_is_accepted_and_equals_robust() -> None:
    """``vce(cluster panelvar)`` is the panel-level cluster, which for this estimator IS the robust VCE.

    MEASURED on StataNow 19.5 (40x8, xtlogit y x, re): plain .12880125, vce(robust) .13062054, and vce(cluster id)
    .13062054 -- identical to robust, because the clusters Stata uses ARE the panels. Accepting the alias is therefore
    exact rather than approximate.

    A cluster variable that does NOT equal the panel is refused rather than silently collapsed onto the panel-robust
    figure, which would be a wrong number wearing a right name.
    """

    frame = _frame()
    ids = frame["id"].to_numpy()
    model = ws.PanelLogit.from_formula("y ~ x", frame, entity="id", time="t")
    robust = model.fit(cov_type="robust")
    clustered = model.fit(cov_type="cluster", cov_kwds={"groups": ids})
    assert float(np.asarray(clustered.bse)[0]) == pytest.approx(float(np.asarray(robust.bse)[0]), rel=1e-12)


def test_jackknife_matches_stata_and_is_not_the_robust_figure() -> None:
    """``vce(jackknife)`` -- refit with one panel dropped at a time, then (G-1)/G * centred SSC.

    MEASURED on StataNow 19.5 (40x8, xtlogit y x, re), standard error on x:
        plain      .13499637
        vce(robust) .14316975
        vce(jackknife) .14608852

    THE BUG THIS GUARDS AGAINST: fit() passed robust=requested != "nonrobust" into _fit_random, so a jackknife
    request computed the jackknife covariance and then had it OVERWRITTEN by the panel-robust sandwich a few lines
    later. vce(jackknife) therefore returned exactly the robust number while the hand-computed jackknife was .14608848.
    The two are separate branches and the flag now reads requested in ("robust", "cluster", "hc0").
    """

    frame = _frame()
    model = ws.PanelLogit.from_formula("y ~ x", frame, entity="id", time="t")
    plain = model.fit(cov_type="nonrobust")
    robust = model.fit(cov_type="robust")
    jackknife = model.fit(cov_type="jackknife")

    se_plain = float(np.asarray(plain.bse)[1])
    se_robust = float(np.asarray(robust.bse)[1])
    se_jack = float(np.asarray(jackknife.bse)[1])
    # the three are distinct: jackknife is NOT an alias of robust
    assert se_jack != pytest.approx(se_robust, rel=1e-6)
    assert se_jack > se_robust > se_plain
    # and the jackknife sits JUST above robust -- Stata's ratio is 1.0204 on its fixture and this one's is 1.0125,
    # so the RATIO IS DATA-DEPENDENT and the assertion is a band rather than a point.
    assert 1.0 < se_jack / se_robust < 1.10
