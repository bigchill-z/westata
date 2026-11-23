"""``vce(oim)`` is Stata's spelling for the default VCE of the ML families, and this package refused it.

Rounds 164-165 fixed the same class of defect twice for the least-squares families (``vce(ols)`` on ``areg`` and
``regress``). This round found the ML counterpart: ``logit y x1 x2, vce(oim)`` was rejected with "unsupported
cov_type 'oim'", while Stata accepts it and it IS the default.

MEASURED on StataNow 19.5 (500 rows), where ``oim`` and the bare command return identical b and bse::

    logit y x1 x2              se 0.11214436  0.09917744  0.09673762
    logit y x1 x2, vce(oim)    se 0.11214436  0.09917744  0.09673762
    logit y x1 x2, vce(robust) se 0.10916968  0.09948995  0.09692907
    logit y x1 x2, vce(cluster g) se 0.11054268 0.09768052 0.09634404

``oim`` is the observed-information matrix, which is what this package's ``nonrobust`` already computes, so the fix
is an alias -- ``_COV_ALIASES = {"oim": "nonrobust"}`` -- rather than a new estimator.

WHY IT BELONGS ON THE WHOLE FAMILY, UNLIKE ``ols``: ``vce(oim)`` is accepted by ``logit``, ``probit``,
``poisson``, ``nbreg`` and the ordered models, because they are ALL maximum-likelihood. ``ols`` was the opposite
case -- accepted by ``regress``/``areg``, refused by ``tobit``. The distinction is which estimator the default VCE
is: a least-squares command names it ``ols``, a likelihood command names it ``oim``.

WHAT IS NOT CLAIMED HERE: ``tobit``'s refusal of ``vce(ols)`` (round 165) is unaffected, since ``tobit``
validates its own ``cov_type`` in ``limited.py`` rather than through this table. ``sureg`` is also unaffected --
its ``vce(unadjusted)``/``vce(robust)``/``vce(cluster)`` were verified separately and match Stata exactly.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, `logit y x1 x2`, order (x1, x2, _cons).
STATA_OIM_SE = [0.11214436, 0.09917744, 0.09673762]
STATA_ROBUST_SE = [0.10916968, 0.09948995, 0.09692907]


def _binary_frame(seed: int = 6601, n: int = 500) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    eta = -0.3 + 0.8 * x1 - 0.5 * x2
    probability = 1.0 / (1.0 + np.exp(-eta))
    y = (rng.uniform(size=n) < probability).astype(float)
    return pd.DataFrame({"y": y, "x1": x1, "x2": x2, "g": np.repeat(np.arange(50), n // 50)})


def _sorted_se(result) -> list[float]:
    return sorted(
        float(v) for v in np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))
    )


def test_logit_accepts_statas_oim_spelling() -> None:
    """THE FIX. `cov_type='oim'` raised ValueError before this round."""

    observed = _sorted_se(
        ws.Logit.from_formula("y ~ x1 + x2", _binary_frame()).fit(cov_type="oim")
    )
    assert observed == pytest.approx(sorted(STATA_OIM_SE), rel=1e-7)


def test_oim_and_the_default_are_identical() -> None:
    default = _sorted_se(ws.Logit.from_formula("y ~ x1 + x2", _binary_frame()).fit())
    by_alias = _sorted_se(
        ws.Logit.from_formula("y ~ x1 + x2", _binary_frame()).fit(cov_type="oim")
    )
    np.testing.assert_allclose(default, by_alias, rtol=0.0, atol=0.0)


def test_robust_differs_from_oim_as_stata_says() -> None:
    observed = _sorted_se(
        ws.Logit.from_formula("y ~ x1 + x2", _binary_frame()).fit(cov_type="robust")
    )
    # rel=1e-6 because the Stata reference is copied to EIGHT significant digits; measured gap 1.15e-7, i.e.
    # agreement to 7 significant digits. A tighter tolerance would measure the transcription (round 165's rule).
    assert observed == pytest.approx(sorted(STATA_ROBUST_SE), rel=1e-6)
    assert not np.allclose(sorted(observed), sorted(STATA_OIM_SE))


@pytest.mark.parametrize(
    "cls, response",
    [
        (ws.Logit, "y"),
        (ws.Probit, "y"),
    ],
)
def test_the_binary_models_accept_oim(cls, response) -> None:
    frame = _binary_frame()
    result = cls.from_formula(f"{response} ~ x1 + x2", frame).fit(cov_type="oim")
    assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))


def test_the_count_models_accept_oim() -> None:
    """`poisson y x1, vce(oim)` and `nbreg y x1, vce(oim)` are both accepted by Stata (measured)."""

    rng = np.random.default_rng(6601)
    n = 300
    x = rng.normal(size=n)
    counts = rng.poisson(np.exp(0.3 + 0.5 * x)).astype(float)
    frame = pd.DataFrame({"y": counts, "x": x})
    for cls in (ws.Poisson, ws.NegativeBinomial):
        result = cls.from_formula("y ~ x", frame).fit(cov_type="oim")
        assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))


def test_the_canonical_cov_map_resolves_oim() -> None:
    """Unit-level check of the alias, so a refactor of the fit path cannot drop it silently."""

    from westata.estimators import discrete

    assert discrete._COV_ALIASES["oim"] == "nonrobust"
    assert "oim" not in discrete._SUPPORTED_COV  # it is an ALIAS, not a canonical value


def test_tobit_also_accepts_oim() -> None:
    """UPDATED BY ROUND 167. This test used to assert that tobit REFUSED `oim`, on the reasoning that it
    validates its own cov_type in `limited.py` and so the discrete-table alias could not reach it.

    That reasoning was about the MECHANISM and it was right -- but the conclusion was wrong: Stata's `tobit`
    accepts `vce(oim)` too (measured: identical b and bse to the bare command), so tobit refusing it was a second
    defect rather than a correct scope boundary. Round 167 added the alias in `tobit.py`.

    What tobit still refuses is `vce(ols)`, which Stata also refuses -- asserted below.
    """

    frame = _binary_frame()
    frame["y"] = np.abs(frame["y"])
    result = ws.Tobit.from_formula("y ~ x1 + x2", frame).fit(cov_type="oim")
    assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))

    with pytest.raises(ValueError, match="tobit"):
        ws.Tobit.from_formula("y ~ x1 + x2", frame).fit(cov_type="ols")


def test_an_unknown_spelling_is_still_refused() -> None:
    with pytest.raises(ValueError, match="cov_type"):
        ws.Logit.from_formula("y ~ x1 + x2", _binary_frame()).fit(cov_type="not_a_vce")
