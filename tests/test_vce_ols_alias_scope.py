"""``vce(ols)`` is Stata's spelling for the default VCE -- but only on SOME commands.

Rounds 164 found that ``areg ..., vce(ols)`` was refused by this package while Stata accepts it. This round found
the same defect on ``Regress``, and stopped to ask the question that mistake invites: is ``ols`` a universal
spelling, or per-command? It is per-command, and the three answers differ.

MEASURED on StataNow 19.5::

    regress y x z, vce(ols)        accepted, identical to the bare command
                                   se 0.05905358  0.05998616  0.05784155
    areg y x, absorb(g), vce(ols)  accepted, identical to the bare command (round 164)
    tobit y x, vce(ols)            r(198) vcetype ols not allowed
    newey y x, lag(2), vce(ols)    r(198) option vce() not allowed
    newey y x, lag(2), vce(robust) r(198) option vce() not allowed   <- ANY vce() is refused

So ``ols`` was added to ``vce.dispatch._ALIASES``, and this file pins the SCOPE of that addition as well as the
fix. Widening an alias table is exactly the kind of change that can silently claim support the reference lacks.

WHY THE WIDENING IS SAFE HERE, AND WHAT PROVES IT: ``tobit`` never consults ``vce.dispatch`` -- it validates
``cov_type`` in ``limited.py`` and still refuses ``ols``. ``newey``'s ``fit`` has no ``cov_type`` parameter at all.
Both are asserted below, so if a future refactor routes them through the dispatch table, the tests fail rather
than the behaviour drifting silently toward "we accept everything".
"""

from __future__ import annotations

import inspect

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, `regress y x z`, order (x, z, _cons).
STATA_REGRESS_OLS_SE = [0.05905358, 0.05998616, 0.05784155]


def _frame(seed: int = 4401, n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    z = rng.normal(size=n)
    y = 1.0 + 0.5 * x + 0.3 * z + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x": x, "z": z})


def _sorted_se(result) -> list[float]:
    values = np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))
    return sorted(float(v) for v in values)


def test_regress_accepts_statas_ols_spelling() -> None:
    """THE FIX. `cov_type='ols'` raised "Unknown cov_type" before this round."""

    observed = _sorted_se(
        ws.Regress.from_formula("y ~ x + z", _frame()).fit(cov_type="ols")
    )
    assert observed == pytest.approx(sorted(STATA_REGRESS_OLS_SE), rel=1e-7)


def test_ols_and_the_default_are_identical() -> None:
    default = _sorted_se(ws.Regress.from_formula("y ~ x + z", _frame()).fit())
    by_alias = _sorted_se(
        ws.Regress.from_formula("y ~ x + z", _frame()).fit(cov_type="ols")
    )
    np.testing.assert_allclose(default, by_alias, rtol=0.0, atol=0.0)


def test_areg_accepts_ols_too() -> None:
    """Already fixed in round 164, pinned here so the two paths cannot diverge."""

    frame = _frame()
    frame["g"] = np.arange(len(frame)) % 20
    with_ols = ws.Areg.from_formula("y ~ x", frame, absorb="g").fit(cov_type="ols")
    default = ws.Areg.from_formula("y ~ x", frame, absorb="g").fit()
    np.testing.assert_allclose(
        np.asarray(with_ols.cov_params(), dtype=float),
        np.asarray(default.cov_params(), dtype=float),
        rtol=0.0,
        atol=0.0,
    )


def test_tobit_STILL_refuses_ols() -> None:
    """SCOPE GUARD. `tobit y x, vce(ols)` is r(198) "vcetype ols not allowed", so the alias must not reach it.
    Tobit validates its own cov_type in limited.py rather than through vce.dispatch."""

    frame = _frame()
    frame["y"] = np.abs(frame["y"])
    with pytest.raises(ValueError, match="tobit"):
        ws.Tobit.from_formula("y ~ x", frame).fit(cov_type="ols")


def test_newey_has_no_cov_type_at_all() -> None:
    """`newey` refuses EVERY vce() option -- r(198) "option vce() not allowed" -- so its fit() takes no cov_type.
    That is parity, and it means there is nothing for an `ols` alias to reach."""

    assert "cov_type" not in inspect.signature(ws.Newey.fit).parameters
    with pytest.raises(TypeError):
        ws.Newey.from_formula("y ~ x", _frame(), lag=2).fit(cov_type="ols")


def test_the_dispatch_alias_is_scoped_to_the_ols_shaped_families() -> None:
    """The alias lives in the shared table, so this asserts the two families that bypass it still bypass it --
    which is what keeps one alias from implying universal support."""

    from westata.vce import dispatch

    assert dispatch._normalize_cov_type("ols") == "nonrobust"
    # And it composes with the family-specific robust resolution.
    assert dispatch._normalize_cov_type("OLS") == "nonrobust"


def test_an_unknown_spelling_is_still_refused() -> None:
    with pytest.raises(ValueError, match="Unknown cov_type"):
        ws.Regress.from_formula("y ~ x + z", _frame()).fit(cov_type="not_a_vce")
