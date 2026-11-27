"""``xtprobit, re vce(robust)``: the cluster-robust sandwich over PANELS.

``xtlogit``/``xtprobit``/``xtpoisson`` accepted only ``cov_type="nonrobust"`` for their random-effects
form, while Stata offers ``vce(robust)`` there. MEASURED on StataNow 19.5 (40 firms x 8 years):

    xtprobit yb x1, re                 se = 0.0768469917,  0.0962918595,  0.5849678444
    xtprobit yb x1, re vce(robust)     se = 0.0629455603,  0.0974587859,  0.4763375409

against this package's::

    base                              se =  0.07684707,  0.09629197,  0.58497493
    robust                            se =  0.06294563,  0.09745899,  0.47634914

i.e. agreement to ~1e-5 relative, which is the numerical-differentiation floor for this estimator.

WHAT THE ESTIMATOR IS: ``B (sum_g s_g s_g') B * G/(G - 1)``, where ``s_g`` is the derivative of
PANEL g's log-likelihood contribution. Grouping by panel rather than by observation is the whole
point -- observations inside a panel are not independent, which is why Stata offers this VCE for the
random-effects estimator in the first place.

``xtpoisson, re vce(robust)`` IS REFUSED, and the reason is recorded rather than papered over: its
dispersion parameter's robust variance comes out 0.26357271 against Stata's 2.0766667567, a
difference of an order of magnitude that points at a scale question (`alpha` versus `lnalpha`). The
base fit agrees with Stata, and ``xtprobit`` has no dispersion parameter, so the helper itself is
sound; options.md records the decision.

``xttobit`` and the ``fe`` forms are ALSO refused, but for a different reason: Stata itself raises
r(198) "vcetype robust not allowed" for them, so refusing keeps parity.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError

#: StataNow 19.5, in Stata's order (x1, _cons, /lnsig2u).
STATA_PROBIT_BASE_SE = [0.0768469917, 0.0962918595, 0.5849678444]
STATA_PROBIT_ROBUST_SE = [0.0629455603, 0.0974587859, 0.4763375409]

#: StataNow 19.5, in Stata's order (x1, _cons, /lnalpha).
STATA_POISSON_BASE_SE = [0.0430945271, 0.0781671448, 0.3263642935]


def _panel(seed: int = 709, *, discrete: bool = True) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    firms, years = 40, 8
    firm = np.repeat(np.arange(firms), years)
    year = np.tile(np.arange(1, years + 1), firms)
    n = firm.size
    x1 = rng.normal(size=n)
    effect = rng.normal(scale=0.8 if discrete else 0.4, size=firms)[firm]
    if discrete:
        outcome = (
            rng.uniform(size=n) < 1.0 / (1.0 + np.exp(-(0.3 + 0.6 * x1 + effect)))
        ).astype(float)
        return pd.DataFrame({"yb": outcome, "x1": x1, "firm": firm, "year": year})
    outcome = rng.poisson(np.exp(0.3 + 0.5 * x1 + effect)).astype(float)
    return pd.DataFrame({"cnt": outcome, "x1": x1, "firm": firm, "year": year})


def _probit_errors(cov_type: str | None = None) -> dict[str, float]:
    model = ws.PanelProbit.from_formula("yb ~ x1", _panel(), entity="firm")
    result = model.fit() if cov_type is None else model.fit(cov_type=cov_type)
    errors = np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))
    return {str(name): float(value) for name, value in zip(result.param_names, errors)}


def _in_stata_order(values: dict[str, float], names: tuple[str, ...]) -> list[float]:
    return [values[name] for name in names]


def test_the_model_based_errors_match_stata() -> None:
    """The base fit must be right before the sandwich on top of it means anything."""

    values = _probit_errors()
    np.testing.assert_allclose(
        _in_stata_order(values, ("x1", "_cons", "lnsig2u")),
        STATA_PROBIT_BASE_SE,
        rtol=1e-4,
    )


def test_the_robust_errors_match_stata() -> None:
    values = _probit_errors("robust")
    np.testing.assert_allclose(
        _in_stata_order(values, ("x1", "_cons", "lnsig2u")),
        STATA_PROBIT_ROBUST_SE,
        rtol=1e-4,
    )


def test_the_robust_and_model_based_variances_differ() -> None:
    """A guard: if robust were silently ignored these would coincide exactly."""

    base = _probit_errors()
    robust = _probit_errors("robust")
    # MEASURED: x1 moves .0768 -> .0629, a 18% shift; ignoring the option would leave it unchanged.
    assert robust["x1"] == pytest.approx(0.0629455603, rel=1e-4)
    assert base["x1"] == pytest.approx(0.0768469917, rel=1e-4)
    assert abs(robust["x1"] - base["x1"]) > 1e-3


def test_the_point_estimates_do_not_move() -> None:
    """A VCE changes the standard errors and nothing else."""

    model = ws.PanelProbit.from_formula("yb ~ x1", _panel(), entity="firm")
    base = np.asarray(model.fit().params, dtype=float)
    robust = np.asarray(model.fit(cov_type="robust").params, dtype=float)
    np.testing.assert_allclose(robust, base, rtol=1e-10)


def test_e_vce_is_published_and_e_vcetype_alongside_it() -> None:
    model = ws.PanelProbit.from_formula("yb ~ x1", _panel(), entity="firm")
    robust = model.fit(cov_type="robust")
    assert robust.e["vce"] == "robust"
    assert robust.e["vcetype"] == "Robust"
    # The model-based fit keeps Stata's own spelling for it.
    base = model.fit()
    assert base.e.get("vce") in (None, "", "oim")


def test_hc0_is_accepted_as_a_synonym() -> None:
    by_robust = _probit_errors("robust")
    by_hc0 = _probit_errors("hc0")
    for name in by_robust:
        assert by_hc0[name] == pytest.approx(by_robust[name], rel=1e-12), name


def test_an_unknown_cov_type_is_rejected() -> None:
    model = ws.PanelProbit.from_formula("yb ~ x1", _panel(), entity="firm")
    with pytest.raises(UnsupportedError):
        model.fit(cov_type="bootstrap")


def test_xtpoisson_base_matches_stata() -> None:
    model = ws.PanelPoisson.from_formula("cnt ~ x1", _panel(discrete=False), entity="firm")
    result = model.fit()
    errors = np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))
    values = {str(n): float(v) for n, v in zip(result.param_names, errors)}
    np.testing.assert_allclose(
        _in_stata_order(values, ("x1", "_cons", "lnalpha")),
        STATA_POISSON_BASE_SE,
        rtol=1e-4,
    )


def test_xtpoisson_robust_is_now_implemented() -> None:
    """This used to be REFUSED. It is implemented: see tests/test_xtpoisson_re_robust.py.

    The construction is identified by two independent measurements rather than guessed: the slopes
    fix the small-sample factor as ABSENT (G/(G-1) and n/(n-1) both miss by 1%+), and solving for the
    dispersion column's multiplier gives the panel's observation count, which means Stata accumulates
    that score per ROW. Together they reproduce [0.0759184, 0.045465, 2.065288] to the digits Stata
    prints.
    """

    model = ws.PanelPoisson.from_formula("cnt ~ x1", _panel(discrete=False), entity="firm", time="year")
    fitted = model.fit(cov_type="robust")
    assert fitted is not None
    assert np.all(np.isfinite(np.asarray(fitted.cov_params(), dtype=float)))


def test_xttobit_robust_is_refused_because_stata_refuses_it() -> None:
    """``xttobit ..., vce(robust)`` raises r(198) on StataNow 19.5."""

    rng = np.random.default_rng(709)
    firms, years = 40, 8
    firm = np.repeat(np.arange(firms), years)
    year = np.tile(np.arange(1, years + 1), firms)
    n = firm.size
    x1 = rng.normal(size=n)
    effect = rng.normal(scale=0.5, size=firms)[firm]
    y = np.maximum(1.5 + 0.6 * x1 + effect + rng.normal(size=n), 0.0)
    frame = pd.DataFrame({"y": y, "x1": x1, "firm": firm, "year": year})
    model = ws.PanelTobit.from_formula("y ~ x1", frame, entity="firm", lower=0.0)
    with pytest.raises((UnsupportedError, Exception)):
        model.fit(cov_type="robust")


def test_the_fe_form_of_xtpoisson_accepts_robust() -> None:
    """THIS TEST USED TO ASSERT THE OPPOSITE, and the assertion was wrong.

    It recorded that `xtpoisson, fe` refuses `vce(robust)` with r(198) "vcetype robust not allowed", and the package
    dutifully refused it. MEASURED on StataNow 19.5:

        xtpoisson y x, fe vce(robust)      e(vce)="robust"   se .03294237   ACCEPTED
        xtpoisson y x, fe vce(cluster id)  r(198) "option cluster not allowed"
        (default)                          e(vce)="oim"      se .03603293

    So robust IS supported and only cluster is refused. The old assertion pinned a false premise in place; see
    error.md 483 for how it was found and round 247 for the first, wrong attempt at the score.
    """

    model = ws.PanelPoisson.from_formula(
        "cnt ~ x1", _panel(discrete=False), entity="firm", method="fe"
    )
    fitted = model.fit(cov_type="robust")
    assert np.all(np.isfinite(np.asarray(fitted.bse, dtype=float)))


def test_the_fe_form_of_xtpoisson_still_refuses_cluster() -> None:
    """The refusal that IS real: Stata answers r(198) "option cluster not allowed"."""

    model = ws.PanelPoisson.from_formula(
        "cnt ~ x1", _panel(discrete=False), entity="firm", method="fe"
    )
    with pytest.raises(Exception, match="cluster"):
        model.fit(
            cov_type="cluster", cov_kwds={"groups": _panel(discrete=False)["firm"]}
        )
