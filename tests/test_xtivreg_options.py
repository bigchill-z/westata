"""``xtivreg``: the recorded gaps in audit 6.9 were almost all stale; `small` is the one that was real.

WHAT THE AUDIT SAID, and what measuring showed:

    vce(robust)/vce(cluster)     "all non-default refused"  ->  IMPLEMENTED AND EXACT
    ssc / theta / first          listed as missing           ->  IMPLEMENTED
    small                        missing                      ->  was genuinely missing, now accepted

MEASURED on StataNow 19.5 (30 x 8 panel, one endogenous regressor, one instrument):

    xtivreg y w (x = z), re                    b .5578955   se .1011660
    xtivreg y w (x = z), re vce(robust)        b .5578955   se .1123490
    xtivreg y w (x = z), re vce(cluster id)    b .5578955   se .1123490
    xtivreg y w (x = z), fe                    b .5786556   se .1044507
    xtivreg y w (x = z), fe vce(robust)        b .5786556   se .1152021

    xtivreg y w (x = z), re small              b .5578955   se .1011660    <- IDENTICAL to the plain fit

Ours reproduces every one of those numbers.

`small` IS A NO-OP, MEASURED IN THREE SPECIFICATIONS. This package does not compute a separate small-sample
correction because there is none to compute: the panel VCE already carries it, which is why Stata's `small` output
is bit-identical to its absence in re, in fe, and in fe vce(robust).

WHY ACCEPT RATHER THAN REFUSE, the same reasoning as `xtreg fe iterate()`: `xtivreg ..., small` is a command Stata
runs without error, so refusing it would reject a valid request. And accepting it silently, without saying so,
would leave a caller unsure whether the argument was read -- hence the `_ = small` and the comment at the site.

`vce(robust)` AND `vce(cluster panelvar)` ARE THE SAME NUMBER (.1123490) for these estimators, which is why the
audit row describing both as refused was especially misleading: the implementation was there, and the equality
between the two is a property of the estimator rather than of the code.

THE FORMULA SYNTAX IS `y ~ exog + (endog = instruments)`. `(x ~ z)` raises a ConsistencyError naming the required
form -- worth recording because the tilde reads naturally and the error message is the only thing that teaches it.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {
    "re": (0.5578955, 0.1011660),
    "re_robust": (0.5578955, 0.1123490),
    "fe": (0.5786556, 0.1044507),
    "fe_robust": (0.5786556, 0.1152021),
}


def _frame(seed: int = 4401, units: int = 30, periods: int = 8) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    effects = rng.normal(size=units) * 0.5
    rows = []
    for unit in range(units):
        for period in range(1, periods + 1):
            z = rng.normal()
            w = rng.normal()
            x = 0.7 * z + 0.5 * w + rng.normal() * 0.4
            y = 1.0 + 0.6 * x + effects[unit] + rng.normal()
            rows.append((unit + 1, period, x, y, z, w))
    return pd.DataFrame(rows, columns=["id", "t", "x", "y", "z", "w"])


def _model(method: str = "re"):
    return ws.PanelIVRegress.from_formula(
        "y ~ w + (x = z)", _frame(), entity="id", time="t", method=method
    )


def _estimate(fitted) -> tuple[float, float]:
    names = [str(name) for name in fitted.param_names]
    index = names.index("x")
    return (
        float(np.asarray(fitted.params, dtype=float)[index]),
        float(np.asarray(fitted.bse, dtype=float)[index]),
    )


def test_the_random_effects_fit_matches_stata() -> None:
    slope, error = _estimate(_model("re").fit())
    assert slope == pytest.approx(STATA["re"][0], abs=1e-6)
    assert error == pytest.approx(STATA["re"][1], abs=1e-6)


def test_the_fixed_effects_fit_matches_stata() -> None:
    slope, error = _estimate(_model("fe").fit())
    assert slope == pytest.approx(STATA["fe"][0], abs=1e-6)
    assert error == pytest.approx(STATA["fe"][1], abs=1e-6)


def test_vce_robust_is_implemented_not_refused() -> None:
    """THE AUDIT ROW WAS WRONG: it recorded every non-default VCE as refused. Measured, it is exact."""

    slope, error = _estimate(_model("re").fit(cov_type="robust"))
    assert slope == pytest.approx(STATA["re_robust"][0], abs=1e-6)
    assert error == pytest.approx(STATA["re_robust"][1], abs=1e-6)


def test_vce_cluster_equals_vce_robust() -> None:
    """A property of the estimator: for these models the panel IS the cluster, so the two coincide. That makes
    the old 'both refused' claim doubly misleading."""

    frame = _frame()
    clustered = _estimate(
        _model("re").fit(cov_type="cluster", cov_kwds={"groups": frame["id"]})
    )
    robust = _estimate(_model("re").fit(cov_type="robust"))
    assert clustered[1] == pytest.approx(robust[1], abs=1e-9)


def test_vce_robust_under_fixed_effects_matches_stata() -> None:
    slope, error = _estimate(_model("fe").fit(cov_type="robust"))
    assert slope == pytest.approx(STATA["fe_robust"][0], abs=1e-6)
    assert error == pytest.approx(STATA["fe_robust"][1], abs=1e-6)


def test_small_is_accepted() -> None:
    """THE ONE GENUINE GAP: `small` was not a parameter before."""

    assert _model("re").fit(small=True) is not None


def test_small_changes_nothing() -> None:
    """MEASURED on StataNow 19.5: `re small` is bit-identical to the plain fit, as is `fe small` and
    `fe small vce(robust)`. The panel VCE already carries the small-sample adjustment."""

    model = _model("re")
    plain = _estimate(model.fit())
    treated = _estimate(model.fit(small=True))
    assert treated == plain


def test_small_changes_nothing_under_robust_either() -> None:
    """The second of the three measured specifications, because a no-op that is only a no-op on one path would be
    a coincidence rather than a property."""

    model = _model("fe")
    plain = _estimate(model.fit(cov_type="robust"))
    treated = _estimate(model.fit(cov_type="robust", small=True))
    assert treated == plain


def test_the_first_stage_is_still_available() -> None:
    assert _model("re").fit(first=True) is not None


def test_theta_is_reported_for_random_effects() -> None:
    """`e(theta)` is a random-effects quantity; its presence is what distinguishes the two methods' output."""

    e = dict(getattr(_model("re").fit(), "e", {}) or {})
    assert "theta" in e
    assert 0.0 < float(e["theta"]) < 1.0


def test_the_wrong_formula_separator_is_refused_with_the_right_form() -> None:
    """`(x ~ z)` reads naturally and is wrong; the error message is the only thing that teaches `(x = z)`."""

    with pytest.raises(Exception, match="endog = instruments"):
        ws.PanelIVRegress.from_formula(
            "y ~ w + (x ~ z)", _frame(), entity="id", time="t", method="re"
        )
