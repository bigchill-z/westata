"""``xtprobit ..., vce(cluster panelvar)``: the panel-level cluster, which IS the robust VCE here.

Section 6.3 listed ``vce(robust/cluster/bootstrap/jackknife)`` as one missing group. ``robust`` was already implemented;
this round adds ``cluster``, and the interesting part is that Stata's clustered VCE for this estimator turns out to be
the same calculation.

MEASURED on StataNow 19.5 (``xtprobit y x, re`` on 40 groups x 10 periods)::

    default         (.1178418, .0887295, .4081924)
    vce(robust)     (.1195232, .0915173, .3752843)
    vce(cluster g)  (.1195232, .0915173, .3752843)   IDENTICAL to robust

That identity is not a coincidence to be tolerated: for a panel estimator the clusters ARE the panels, so the clustered
sandwich and the robust sandwich are the same object. Accepting ``cluster`` as an alias is therefore exact.

A CLUSTER VARIABLE OTHER THAN THE PANEL VARIABLE IS STILL REFUSED. That is a genuinely different sandwich -- clusters
crossing panel boundaries -- and this package does not compute it.

``bootstrap``/``jackknife`` remain gaps and keep their own row; the audit had all four on one line, which is why
``robust`` looked missing too.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, looked up BY NAME below -- this package stores (_cons, x, lnsig2u) while Stata prints
#: (x, _cons, /lnsig2u), and indexing across the two orders is a mistake this session has made repeatedly.
STATA_DEFAULT = {"_cons": 0.1178418, "x": 0.0887295, "lnsig2u": 0.4081924}
STATA_ROBUST = {"_cons": 0.1195232, "x": 0.0915173, "lnsig2u": 0.3752843}

#: `lnsig2u` AGREES ONLY TO ABOUT 5e-5, not to the printed digits: like `frontier`'s `/lnsig2u` it is the weakly
#: identified variance direction, so its curvature -- and hence its standard error -- depends on where the optimiser
#: stops. The mean parameters are exact; the variance parameter is not asserted tightly anywhere in this file.
LOOSE = {"lnsig2u": 1e-4}


def _frame(seed: int = 4401, panels: int = 40, periods: int = 10) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = panels * periods
    groups = np.repeat(np.arange(panels), periods)
    times = np.tile(np.arange(1, periods + 1), panels)
    x = rng.normal(size=n)
    effect = np.repeat(rng.normal(size=panels) * 0.5, periods)
    y = (0.3 + 0.5 * x + effect + rng.normal(size=n) > 0).astype(float)
    return pd.DataFrame({"y": y, "x": x, "g": groups, "t": times})


def _model():
    return ws.PanelProbit.from_formula("y ~ x", _frame(), entity="g", time="t")


def _errors(**kwargs) -> dict[str, float]:
    fitted = _model().fit(**kwargs)
    names = [str(name) for name in fitted.param_names]
    values = np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))
    return dict(zip(names, [float(v) for v in values]))


def test_cluster_is_accepted() -> None:
    """THE FEATURE: it used to raise UnsupportedError."""

    frame = _frame()
    fitted = _model().fit(cov_type="cluster", cov_kwds={"groups": frame["g"]})
    assert fitted is not None


def test_cluster_equals_robust() -> None:
    """The identity that makes this an exact alias rather than an approximation."""

    frame = _frame()
    clustered = _errors(cov_type="cluster", cov_kwds={"groups": frame["g"]})
    robust = _errors(cov_type="robust")
    assert clustered.keys() == robust.keys()
    for name in robust:
        assert clustered[name] == pytest.approx(robust[name], rel=1e-12), name


def test_the_robust_errors_match_stata() -> None:
    produced = _errors(cov_type="robust")
    for name, want in STATA_ROBUST.items():
        tolerance = LOOSE.get(name, 5e-6)
        assert produced[name] == pytest.approx(want, abs=tolerance), name


def test_the_default_errors_match_stata() -> None:
    produced = _errors()
    for name, want in STATA_DEFAULT.items():
        tolerance = LOOSE.get(name, 5e-6)
        assert produced[name] == pytest.approx(want, abs=tolerance), name


def test_clustering_some_other_variable_is_refused() -> None:
    """A cluster variable that crosses panel boundaries is a different sandwich, not this one."""

    frame = _frame()
    frame["other"] = np.repeat(np.arange(20), 20)
    with pytest.raises(Exception, match="PANEL variable"):
        _model().fit(cov_type="cluster", cov_kwds={"groups": frame["other"]})


def test_the_refusal_explains_the_identity() -> None:
    frame = _frame()
    frame["other"] = np.repeat(np.arange(20), 20)
    with pytest.raises(Exception) as captured:
        _model().fit(cov_type="cluster", cov_kwds={"groups": frame["other"]})
    message = str(captured.value)
    assert "vce(robust)" in message


def test_the_resampling_forms_remain_gaps() -> None:
    for cov_type in ("bootstrap", "jackknife"):
        with pytest.raises(Exception):
            _model().fit(cov_type=cov_type)


def test_an_unknown_cov_type_lists_what_is_supported() -> None:
    with pytest.raises(Exception) as captured:
        _model().fit(cov_type="not_a_real_vce")
    message = str(captured.value)
    assert "robust" in message
    assert "cluster" in message
