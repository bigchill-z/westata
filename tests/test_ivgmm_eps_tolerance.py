"""``ivregress gmm ..., eps() / weps()``: accepted only with ``igmm``, because Stata refuses them otherwise.

Section 4.5 recorded ``eps()``/``weps()`` as missing. They are implemented this round, but the interesting part is the
scope rather than the plumbing.

MEASURED on StataNow 19.5 (400 rows, means far from zero so the optimisation has something to do)::

    ivregress gmm ..., eps(1e-12)    FAILS: option eps() not allowed with two-step GMM   r(198)
    ivregress gmm ..., weps(1e-12)   FAILS: option weps() not allowed with two-step GMM  r(198)

    ivregress gmm ..., igmm             w .5118680785
    ivregress gmm ..., igmm eps(1e-12)  w .5118680785   IDENTICAL
    ivregress gmm ..., igmm weps(1e-12) w .5118680785   IDENTICAL

So the two tolerances are ``igmm``-only, and under ``igmm`` tightening them to 1e-12 changes nothing at all -- the
backend converges well before either ceiling. Accepting them for two-step GMM would therefore have looked harmless
(it changes no number) while accepting a request Stata rejects, which is the failure mode this session has recorded
several times; they are refused instead.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, in this package's order (Intercept, x, w).
STATA_IGMM = [0.7767800361, 0.3406620244, 0.5118680785]


def _frame(seed: int = 4401, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n) + 5.0
    z1 = rng.normal(size=n) + 3.0
    z2 = rng.normal(size=n)
    u = rng.normal(size=n)
    w = 0.4 * x + 0.3 * u + 0.7 * z1 + 0.4 * z2
    y = 1.0 + 0.5 * w + 0.3 * x + u
    return pd.DataFrame({"y": y, "w": w, "x": x, "z1": z1, "z2": z2})


def _fit(**kwargs):
    return ws.IVGMM.from_formula("y ~ 1 + x + [w ~ z1 + z2]", _frame()).fit(**kwargs)


def test_eps_is_accepted_with_igmm() -> None:
    """THE FEATURE: the keyword did not exist."""

    assert _fit(igmm=True, eps=1e-12) is not None


def test_weps_is_accepted_with_igmm() -> None:
    assert _fit(igmm=True, weps=1e-12) is not None


@pytest.mark.parametrize("keyword", ["eps", "weps"])
def test_each_is_refused_without_igmm(keyword: str) -> None:
    """Stata rejects both for two-step GMM (r(198)), so accepting them would invent behaviour the reference lacks --
    even though it would change no number."""

    with pytest.raises(Exception, match="only allowed with igmm"):
        _fit(**{keyword: 1e-12})


def test_the_refusal_names_statas_rule() -> None:
    with pytest.raises(Exception) as captured:
        _fit(eps=1e-12)
    message = str(captured.value)
    assert "two-step GMM" in message
    assert "r(198)" in message


def test_the_refusal_message_is_one_sentence_not_a_tuple() -> None:
    """The first version passed several strings to the exception, so str(exc) rendered a tuple repr."""

    with pytest.raises(Exception) as captured:
        _fit(eps=1e-12)
    message = str(captured.value)
    assert not message.startswith("(")
    assert "', '" not in message


def test_the_tolerance_does_not_change_the_estimates() -> None:
    """Under igmm the backend converges well before either ceiling, so the numbers are byte-identical. Asserted
    explicitly because a test that merely checked "it runs" would hide a tolerance that was silently mis-wired."""

    plain = np.asarray(_fit(igmm=True).params, dtype=float)
    tightened = np.asarray(_fit(igmm=True, eps=1e-12).params, dtype=float)
    np.testing.assert_allclose(plain, tightened, rtol=1e-12)


def test_the_igmm_estimates_match_stata() -> None:
    fitted = _fit(igmm=True)
    params = dict(zip([str(n) for n in fitted.param_names], np.asarray(fitted.params, dtype=float)))
    assert params["Intercept"] == pytest.approx(STATA_IGMM[0], abs=5e-7)
    assert params["x"] == pytest.approx(STATA_IGMM[1], abs=5e-7)
    assert params["w"] == pytest.approx(STATA_IGMM[2], abs=5e-7)


def test_they_are_gmm_only() -> None:
    """2SLS and LIML are not iterative GMM and must reject the keywords outright."""

    for cls in (ws.IV2SLS, ws.IVLIML):
        with pytest.raises(TypeError):
            cls.from_formula("y ~ 1 + x + [w ~ z1 + z2]", _frame()).fit(eps=1e-12)
