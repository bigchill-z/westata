"""``vce(opg)`` for the limited-dependent family: ``(sum s s')^-1``, one fix for two commands.

``truncreg`` and ``intreg`` refused ``vce(opg)`` with a message claiming the OPG "must score a
different parameterisation of the scale", based on the observation that the opg/robust ratio is not
constant. THE OBSERVATION WAS RIGHT AND IT WAS THE CLUE: a ratio that varies means a different
MATRIX STRUCTURE, not a different factor. The discrete family had already settled the same question --
OPG is the INVERSE of the outer product of gradients, not a sandwich around it.

MEASURED on StataNow 19.5, ``truncreg y x1 x2, ll(0.5)`` on 252 rows after truncation (Stata's order
is ``x1, x2, _cons, /sigma``)::

    oim     0.098111468  0.0937571138  0.1558955382  0.0795696185
    robust  0.0889050682 0.0854158142  0.1546371046  0.0809006953
    opg     0.109085251  0.1049580664  0.1583213444  0.0787965594

``inv(S'S)`` reproduces all four to 1e-8, INCLUDING ``/sigma``.

An earlier attempt multiplied the scale row and column by the sigma estimate because the ratio
between Stata's opg sigma entry and the raw one happened to equal sigma (0.95341748 against an
estimate of 0.95341733). That was a coincidence of the intermediate numbers I was comparing, not a
missing Jacobian -- applying it made the fit WORSE (0.07512599). The raw inverse is right.

``intreg``, which reports ``/lnsigma`` rather than ``/sigma``, matches too and needs no scale factor
at all. That is why the fix carries no per-command branch: the score is already in the reported
parameterisation.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, `truncreg y x1 x2, ll(0.5)`, order (x1, x2, _cons, /sigma).
STATA_TRUNCREG = {
    "oim": [0.098111468, 0.0937571138, 0.1558955382, 0.0795696185],
    "robust": [0.0889050682, 0.0854158142, 0.1546371046, 0.0809006953],
    "opg": [0.109085251, 0.1049580664, 0.1583213444, 0.0787965594],
}
#: StataNow 19.5, `intreg lo hi x1`, order (x1, _cons, /lnsigma).
STATA_INTREG = {
    "oim": [0.0726345771, 0.0688278273, 0.0482607015],
    "robust": [0.0791728175, 0.0720256074, 0.060117183],
    "opg": [0.0689220477, 0.0697498378, 0.0408271483],
}


def _truncated_frame(seed: int = 4401) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 400
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    y = 1.0 + 0.6 * x1 - 0.3 * x2 + rng.normal(size=n)
    keep = y > 0.5
    return pd.DataFrame({"y": y[keep], "x1": x1[keep], "x2": x2[keep]})


def _interval_frame(seed: int = 4401) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 300
    x1 = rng.normal(size=n)
    y = 1.0 + 0.5 * x1 + rng.normal(size=n)
    return pd.DataFrame(
        {
            "lo": np.where(y < -1.0, -np.inf, y),
            "hi": np.where(y > 2.0, np.inf, y),
            "x1": x1,
        }
    )


def _errors(result) -> dict[str, float]:
    values = np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))
    return {str(n): float(v) for n, v in zip(result.param_names, values)}


@pytest.mark.parametrize("cov_type", ["oim", "robust", "opg"])
def test_truncreg_matches_stata(cov_type: str) -> None:
    model = ws.TruncatedRegress.from_formula("y ~ x1 + x2", _truncated_frame(), lower=0.5)
    # Stata's token for the model-based matrix is "oim"; the package spells the REQUEST "nonrobust".
    request = "nonrobust" if cov_type == "oim" else cov_type
    values = _errors(model.fit(cov_type=request))
    expected = STATA_TRUNCREG[cov_type]
    # Stata's order is (x1, x2, _cons, /sigma); compare by name.
    for name, target in zip(("x1", "x2", "Intercept", "/sigma"), expected):
        assert values[name] == pytest.approx(target, rel=1e-6), (cov_type, name)


@pytest.mark.parametrize("cov_type", ["oim", "robust", "opg"])
def test_intreg_matches_stata(cov_type: str) -> None:
    """`intreg` reports /lnsigma, so it exercises a differently-scaled scale parameter."""

    model = ws.IntervalRegress.from_formula("lo hi ~ x1", _interval_frame())
    request = "nonrobust" if cov_type == "oim" else cov_type
    values = _errors(model.fit(cov_type=request))
    for name, target in zip(("x1", "Intercept", "/lnsigma"), STATA_INTREG[cov_type]):
        assert values[name] == pytest.approx(target, rel=1e-6), (cov_type, name)


def test_opg_is_not_a_sandwich_of_the_scores() -> None:
    """The heart of the fix: `inv(S'S)`, not `B (S'S) B`.

    If somebody "restores" the sandwich the regressor entries move by ~20%, which is exactly the
    variation that made the ratio look non-constant.
    """

    model = ws.TruncatedRegress.from_formula("y ~ x1 + x2", _truncated_frame(), lower=0.5)
    values = _errors(model.fit(cov_type="opg"))
    assert values["x1"] == pytest.approx(0.109085251, rel=1e-6)
    robust = _errors(model.fit(cov_type="robust"))
    assert abs(values["x1"] - robust["x1"]) > 1e-2


def test_the_three_vces_are_three_different_matrices() -> None:
    model = ws.TruncatedRegress.from_formula("y ~ x1 + x2", _truncated_frame(), lower=0.5)
    oim = _errors(model.fit(cov_type="nonrobust"))
    robust = _errors(model.fit(cov_type="robust"))
    opg = _errors(model.fit(cov_type="opg"))
    assert oim["x1"] != pytest.approx(robust["x1"], rel=1e-6)
    assert oim["x1"] != pytest.approx(opg["x1"], rel=1e-6)
    assert robust["x1"] != pytest.approx(opg["x1"], rel=1e-6)


def test_the_point_estimates_do_not_move() -> None:
    model = ws.TruncatedRegress.from_formula("y ~ x1 + x2", _truncated_frame(), lower=0.5)
    base = np.asarray(model.fit().params, dtype=float)
    for cov_type in ("robust", "opg"):
        moved = np.asarray(model.fit(cov_type=cov_type).params, dtype=float)
        # rtol 1e-9: the optimizer re-solves on each call and lands ~6e-10 away, which is its
        # convergence tolerance rather than a VCE effect.
        np.testing.assert_allclose(moved, base, rtol=1e-9)


def test_opg_reports_its_own_label() -> None:
    model = ws.TruncatedRegress.from_formula("y ~ x1 + x2", _truncated_frame(), lower=0.5)
    assert model.fit(cov_type="opg").e["vce"] == "opg"


def test_the_sigma_entry_is_not_double_scaled() -> None:
    """A regression guard on a mistake that was made and reverted.

    Multiplying the scale row and column by the sigma estimate (0.95341733) produced 0.07512599
    instead of Stata's 0.0787965594 -- a ~5% error that is easy to mistake for a Jacobian.
    """

    model = ws.TruncatedRegress.from_formula("y ~ x1 + x2", _truncated_frame(), lower=0.5)
    values = _errors(model.fit(cov_type="opg"))
    assert values["/sigma"] == pytest.approx(0.0787965594, rel=1e-6)
    assert abs(values["/sigma"] - 0.07512599) > 1e-4
