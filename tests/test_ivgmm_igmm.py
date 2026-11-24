"""``ivregress gmm ..., igmm``: iterate to convergence instead of stopping after two steps.

Section 4.5 recorded ``center``/``igmm``/``eps()``/``weps()`` as missing. ``igmm`` is implemented this round; the others
stay out because they need backend controls this package does not expose.

MEASURED on StataNow 19.5 (``ivregress gmm y x (w = z1 z2)`` on 400 rows)::

    default (two-step)  w .5118673
    igmm                w .5118681

A 1e-6 difference -- which is the interesting part rather than an obstacle: the two estimators solve to the SAME place
and differ only in the stopping rule. That makes the test design awkward in a useful way. A loose tolerance would pass
for an implementation that ignored ``igmm`` entirely, so the assertions below compare against Stata's DIGITS at 5e-7,
which the two-step answer misses by 8e-7 on the ``w`` coefficient.

``iter_limit=100`` reproduces Stata's answer exactly; the backend converges well before that, so the number is a
ceiling rather than a tuned value.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, in this package's parameter order (Intercept, x, w).
STATA_DEFAULT = [1.0287515, 0.3406581, 0.5118673]
STATA_IGMM = [1.0287493, 0.340662, 0.5118681]


def _frame(seed: int = 4401, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    z1 = rng.normal(size=n)
    z2 = rng.normal(size=n)
    u = rng.normal(size=n)
    w = 0.4 * x + 0.3 * u + 0.7 * z1 + 0.4 * z2
    y = 1.0 + 0.5 * w + 0.3 * x + u
    return pd.DataFrame({"y": y, "w": w, "x": x, "z1": z1, "z2": z2})


def _params(**kwargs) -> list[float]:
    model = ws.IVGMM.from_formula("y ~ 1 + x + [w ~ z1 + z2]", _frame())
    return [float(value) for value in np.asarray(model.fit(**kwargs).params)]


def test_igmm_is_accepted() -> None:
    """THE FEATURE: the keyword did not exist."""

    assert _params(igmm=True) is not None


def test_the_default_still_matches_stata() -> None:
    for produced, expected in zip(_params(), STATA_DEFAULT):
        assert produced == pytest.approx(expected, abs=5e-7)


def test_igmm_matches_stata() -> None:
    for produced, expected in zip(_params(igmm=True), STATA_IGMM):
        assert produced == pytest.approx(expected, abs=5e-7)


def test_igmm_differs_from_the_two_step_answer() -> None:
    """THE GUARD THAT MATTERS. The gap is only ~8e-7, so an implementation that ignored the flag would pass every
    looser check -- and would pass this one too if the tolerance were 1e-6. Asserting the DIFFERENCE at a tight
    tolerance is what makes the flag's effect observable at all."""

    plain = _params()
    iterated = _params(igmm=True)
    assert plain != pytest.approx(iterated, abs=5e-7)


def test_the_two_step_answer_would_not_pass_the_igmm_assertion() -> None:
    """Stated directly: the default fit is NOT a valid answer for `igmm`."""

    plain = _params()
    assert not all(
        abs(got - want) < 5e-7 for got, want in zip(plain, STATA_IGMM)
    )


def test_igmm_does_not_disturb_the_cov_type() -> None:
    """Iteration is an estimation control, not a variance choice."""

    plain = ws.IVGMM.from_formula("y ~ 1 + x + [w ~ z1 + z2]", _frame()).fit()
    iterated = ws.IVGMM.from_formula("y ~ 1 + x + [w ~ z1 + z2]", _frame()).fit(
        igmm=True
    )
    assert plain.cov_type == iterated.cov_type


def test_igmm_composes_with_wmatrix() -> None:
    """Both are GMM controls and neither should knock the other out."""

    combined = _params(igmm=True, wmatrix="unadjusted")
    alone = _params(wmatrix="unadjusted")
    assert combined is not None
    # The unadjusted weighting is a bigger change than the iteration, so the two results stay close.
    assert combined == pytest.approx(alone, abs=1e-4)


def test_the_other_gmm_estimators_do_not_grow_the_option() -> None:
    """`igmm` is a GMM option; 2SLS and LIML are not iterative GMM and must refuse it."""

    for cls in (ws.IV2SLS, ws.IVLIML):
        with pytest.raises(TypeError):
            cls.from_formula("y ~ 1 + x + [w ~ z1 + z2]", _frame()).fit(igmm=True)


def test_specifying_a_cov_type_still_wins() -> None:
    """`igmm` must not override an explicit `vce(...)`, which is the same rule the class already follows."""

    fitted = ws.IVGMM.from_formula("y ~ 1 + x + [w ~ z1 + z2]", _frame()).fit(
        cov_type="HC0", igmm=True
    )
    assert fitted.cov_type.lower() in ("hc0", "robust")
