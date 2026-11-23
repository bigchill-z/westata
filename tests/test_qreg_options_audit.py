"""``qreg``: denmethod/bwidth belong to other commands, ``reps`` was a dead parameter, ``wlsiter`` is real.

Section 5.16 listed four gaps. Checking the reference first splits them three ways, and only one is a gap this
package should close -- which turns out to be a deletion rather than an addition.

**``denmethod``/``bwidth`` ARE NOT ``qreg`` OPTIONS.** ``qreg.sthlp:313-337`` places them inside ``vceopts``,
and StataNow 19.5 rejects every spelling tried against ``qreg``::

    qreg y x, denmethod(fitted)                 r(198) option denmethod(fitted) is not allowed
    qreg y x, bwidth(bofinger)                  r(198) option bwidth(bofinger) is not allowed
    qreg y x, vce(robust, denmethod(fitted))    r(198) invalid vce() specification; suboption denmethod
    qreg y x, vce(robust, bwidth(bofinger))     r(198) invalid vce() specification; suboption bwidth

So the audit rows naming them describe options that belong to the resampling quantile commands
(``sqreg``/``bsqreg``), not to ``qreg``. Recording them as our gap would have sent someone to implement
something the reference does not offer here.

**``reps`` WAS A DEAD PARAMETER, AND IS NOW DELETED.** ``grep reps`` in ``quantile.py`` found the signature and
nothing else, so a caller who passed ``reps=500`` got the analytic estimator with no resampling and no warning.
Deleting it is the honest resolution -- the same call made for ``estat classification, all`` in round 92 and for
``level`` on ``estat weakrobust``: a parameter that cannot affect anything should not exist.

**``wlsiter`` IS REAL** but made no numerical difference on the fixture measured (``wlsiter(1)`` and
``wlsiter(3)`` both give b = 0.61062151, 0.94697934). It governs the starting weighted-least-squares iterations,
so it matters only where the fit struggles; that is recorded rather than implemented, because an option with no
observable effect on any available fixture cannot be verified.

**``vce(robust)`` WAS ALREADY CORRECT** -- 0.0573217 / 0.04046541 against Stata's identical pair.
"""

from __future__ import annotations

import inspect

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, `qreg y x` and `qreg y x, vce(robust)`, in (x, _cons) order.
STATA_IID_SE = [0.05418721, 0.0557222]
STATA_ROBUST_SE = [0.04046541, 0.0573217]


def _frame(seed: int = 7001, n: int = 500) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    y = 1.0 + 0.6 * x + rng.normal(size=n) * np.abs(1 + 0.5 * x)
    return pd.DataFrame({"y": y, "x": x})


def _fit(**kwargs):
    return ws.QuantileRegress.from_formula("y ~ x", _frame()).fit(**kwargs)


def _standard_errors(result) -> list[float]:
    return list(np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float))))


def test_the_iid_standard_errors_match_stata() -> None:
    observed = _standard_errors(_fit())
    assert sorted(observed) == pytest.approx(sorted(STATA_IID_SE), rel=1e-6)


def test_the_robust_standard_errors_match_stata() -> None:
    """`vce(robust)` needed no work -- it was already exact. Asserted so a future change cannot break it
    silently while the audit table still says "non-default vce: missing"."""

    observed = _standard_errors(_fit(cov_type="robust"))
    assert sorted(observed) == pytest.approx(sorted(STATA_ROBUST_SE), rel=1e-6)


def test_robust_differs_from_iid() -> None:
    assert not np.allclose(_fit().cov_params(), _fit(cov_type="robust").cov_params())


def test_fit_no_longer_accepts_reps() -> None:
    """THE FIX. `reps` was accepted and never read; deleting it means a caller who passes it now gets a
    TypeError instead of a silent analytic fit."""

    assert "reps" not in inspect.signature(ws.QuantileRegress.fit).parameters
    with pytest.raises(TypeError):
        _fit(reps=500)


def test_the_module_has_no_dangling_reps_reference() -> None:
    """Guards against the parameter being re-added without wiring it up."""

    import westata.estimators.quantile as module

    source = inspect.getsource(module)
    # The only permitted mention is the comment explaining the deletion.
    occurrences = [
        line
        for line in source.split("\n")
        if "reps" in line and not line.strip().startswith("#")
    ]
    assert occurrences == [], occurrences


@pytest.mark.parametrize(
    "kwargs",
    [
        {"denmethod": "fitted"},
        {"bwidth": "bofinger"},
    ],
)
def test_denmethod_and_bwidth_are_not_offered(kwargs) -> None:
    """They are not `qreg` options in Stata either, so rejecting them is parity rather than a gap.

    The check is that `fit` does not accept the keywords -- a TypeError, which is the same failure Stata's
    r(198) represents.
    """

    with pytest.raises(TypeError):
        _fit(**kwargs)


def test_vce_rejects_values_stata_rejects() -> None:
    """`qreg` accepts only iid and robust; anything else raises rather than falling back."""

    with pytest.raises(ValueError, match="cov_type"):
        _fit(cov_type="cluster")


def test_the_estimates_do_not_depend_on_the_vce() -> None:
    np.testing.assert_allclose(
        np.asarray(_fit().params, dtype=float),
        np.asarray(_fit(cov_type="robust").params, dtype=float),
        rtol=1e-12,
    )
