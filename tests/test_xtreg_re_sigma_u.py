"""``xtreg, re``'s sigma_u: the DEFAULT consistent estimator is now exact; ``sa`` is refused.

options.md 之三十四 recorded that this package implemented Swamy-Arora while Stata's DEFAULT is a
different ("consistent") estimator, leaving sigma_u 0.14% high on an unbalanced panel. The default
is now exact; the Swamy-Arora branch is refused with its reason.

MEASURED on StataNow 19.5 (40 groups, 4-6 periods, n=201)::

    default   sigma_u = .84438837   sigma_e = .97355043   rho = .42930822
    sa        sigma_u = .85726469   sigma_e = .97355043   rho = .43673938
    (before this round) sigma_u = .84755992   <- between the two, matching neither

THE FIX IS ONE TERM. The decomposition is `sigma_u^2 = s_b^2 - sigma_e^2 / T_bar`, and `T_bar` was
the ARITHMETIC mean n/G = 4.975. Stata uses the HARMONIC mean of the group sizes, 4.83870968:

    arithmetic -> .84755992   (matches nothing)
    harmonic   -> .84438837   (Stata's default, exactly)

The balanced case could never have shown this, because the two means coincide there.

WHY ``sa`` IS STILL REFUSED. `xtreg_re.ado:245-247` writes the Swamy-Arora branch as

    s_u = sqrt( (ubPub - (n - K) * s_e^2) / (n - tr) )

with `ubPub` a GLS-weighted panel-mean quadratic form (:220-227 accumulates with
`[iweight = 1/i_obs2]` and `glsmat`) and `tr = trace(syminv(X'PX) X'X)` under the RE covariance.
Reproducing it needs that accumulation; three structural approximations were tried this round and
none reached .85726469, so the branch refuses rather than returning a sigma_u that is neither of
Stata's two values -- it would propagate into rho, theta, and the GLS weights of every later fit.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA_DEFAULT = {"sigma_u": 0.84438837, "sigma_e": 0.97355043, "rho": 0.42930822}
STATA_SA_SIGMA_U = 0.85726469


def _frame(seed: int = 4401) -> pd.DataFrame:
    """Unbalanced: 40 groups with 4, 5 or 6 periods -- the case that exposes T_bar."""

    rng = np.random.default_rng(seed)
    rows = []
    for gi in range(40):
        effect = rng.normal() * 0.8
        periods = 4 + (gi % 3)
        for ti in range(periods):
            rows.append((gi + 1, ti + 1, effect, rng.normal(), rng.normal()))
    d = pd.DataFrame(rows, columns=["g", "t", "ge", "e", "u"])
    d["x"] = rng.normal(size=len(d))
    d["y"] = 1.0 + 0.5 * d["x"] + d["ge"] + d["u"]
    return d


def _model():
    return ws.PanelRegressRE.from_formula("y ~ x", _frame(), entity="g", time="t")


def _components(**kwargs) -> dict[str, float]:
    fitted = _model().fit(**kwargs)
    e = dict(getattr(fitted, "e", {}) or {})
    return {name: float(e[name]) for name in ("sigma_u", "sigma_e", "rho")}


def test_the_default_sigma_u_matches_stata() -> None:
    """THE FIX: it was .84755992, between Stata's two values and equal to neither."""

    produced = _components()
    assert produced["sigma_u"] == pytest.approx(STATA_DEFAULT["sigma_u"], abs=5e-8)


def test_the_default_sigma_e_matches_stata() -> None:
    """sigma_e was already exact, which is what localised the error to the panel term."""

    assert _components()["sigma_e"] == pytest.approx(STATA_DEFAULT["sigma_e"], abs=5e-8)


def test_the_default_rho_matches_stata() -> None:
    """rho follows from the two; asserting it catches a sigma_u that is right for the wrong reason."""

    assert _components()["rho"] == pytest.approx(STATA_DEFAULT["rho"], abs=5e-8)


def test_the_harmonic_mean_is_what_makes_it_right() -> None:
    """Arithmetic T_bar gives .84755992. Pinned so the arithmetic mean cannot creep back."""

    frame = _frame()
    sizes = frame.groupby("g").size().to_numpy().astype(float)
    arithmetic = float(sizes.mean())
    harmonic = float(len(sizes) / np.sum(1.0 / sizes))
    assert arithmetic != pytest.approx(harmonic, rel=1e-3)
    # The default fit lands on the harmonic branch's value.
    assert _components()["sigma_u"] == pytest.approx(STATA_DEFAULT["sigma_u"], abs=5e-8)


def test_sa_is_refused_with_its_reason() -> None:
    """Stata offers it and it gives a different number (.85726469). The GLS quadratic form the ado
    uses is not built here, so the option refuses instead of returning an approximation."""

    with pytest.raises(Exception, match="sa=True is not available"):
        _model().fit(sa=True)


def test_the_refusal_explains_and_points_at_the_default() -> None:
    with pytest.raises(Exception) as captured:
        _model().fit(sa=True)
    message = str(captured.value)
    assert "xtreg_re.ado:245-247" in message
    assert "DEFAULT consistent estimator IS implemented" in message


def test_sa_refusal_does_not_change_the_default_fit() -> None:
    before = _components()
    with pytest.raises(Exception):
        _model().fit(sa=True)
    after = _components()
    assert before == after


def test_a_balanced_panel_agrees_on_both_means() -> None:
    """The reason the bug survived: with a balanced panel n/G IS the harmonic mean."""

    rng = np.random.default_rng(7)
    rows = []
    for gi in range(30):
        effect = rng.normal() * 0.5
        for ti in range(6):
            rows.append((gi + 1, ti + 1, effect, rng.normal()))
    d = pd.DataFrame(rows, columns=["g", "t", "ge", "u"])
    d["x"] = rng.normal(size=len(d))
    d["y"] = 1.0 + 0.4 * d["x"] + d["ge"] + d["u"]
    sizes = d.groupby("g").size().to_numpy().astype(float)
    assert float(sizes.mean()) == pytest.approx(
        float(len(sizes) / np.sum(1.0 / sizes)), rel=1e-12
    )
