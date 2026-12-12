"""``xtgls, panels(correlated)`` on a rank-deficient Sigma: Stata's g2-inverse, not pinv.

WHY THIS FILE EXISTS
--------------------
This was the last panel command that did not match Stata, and it did not match for a reason
that was itself misdiagnosed for a while: the module used ``numpy.linalg.pinv``, and a note
in the source argued that NO generalized inverse could reproduce Stata because Stata's
``b`` left a nonzero score under "our" normal equations.

That argument was wrong, and the way it was wrong is worth keeping in view: the score was
computed against the MOORE-PENROSE inverse. Stata uses a different one, so of course the
score was nonzero -- it was a statement about the comparison, not about Stata.

``xtgls.ado:357`` is ``mat `Ei' = syminv(`E')``. ``syminv()`` is an alias of ``invsym()``,
a symmetric SWEEP that keeps the largest remaining pivots and ZEROES whole rows/columns,
producing a g2-inverse. On the 30x6 reference panel it keeps pivot rows 3, 7, 15, 16, 21, 29
(1-based), and that choice changes the estimate by 21%.

Every number asserted below was printed by StataNow 19.5 (MP) and is transcribed from
``retest/stata_output/panel.md`` (line noted) and the full-precision capture in
``PANEL_IRREPRODUCIBLE.md``.
"""

from __future__ import annotations

import itertools
import warnings

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.estimators.panel_iv import syminv

# Stata e(b), full precision (retest/capture_xtgls_eb.py).
STATA_B = np.array([0.73554500333377237, -0.66987481389134540, 0.89660023036396375])
# Stata's PRINTED coefficients and standard errors (panel.md:36-38) -- what a reader sees.
STATA_PRINTED_B = np.array([0.735545, -0.6698748, 0.8966002])
STATA_PRINTED_SE = np.array([0.1035763, 0.1293626, 0.0732371])
# e(chi2), e(n_cv), e(df_pear) from ereturn list.
STATA_CHI2 = 73.78852835225658
STATA_N_CV = 465
STATA_DF_PEAR = -288
# The pivot rows Stata's syminv keeps, 1-based (PANEL_IRREPRODUCIBLE.md).
STATA_PIVOTS_1BASED = [3, 7, 15, 16, 21, 29]


def _frame() -> pd.DataFrame:
    """The 30x6 panel the capture ran on (byte-identical to _capture_all_stata.py)."""

    rng = np.random.default_rng(2026)
    rows = []
    for i in range(30):
        u = rng.normal()
        for t in range(6):
            x1 = rng.normal()
            x2 = rng.normal()
            z = rng.normal()
            y = 1.0 + 0.8 * x1 - 0.5 * x2 + u + rng.normal(scale=0.5)
            yb = int(y + rng.logistic() > 0.9)
            yc = int(rng.poisson(np.exp(0.5 + 0.4 * x1 - 0.2 * x2 + 0.3 * u)))
            rows.append((i, t, y, x1, x2, z, yb, yc, max(0.0, y)))
    return pd.DataFrame(
        rows, columns=["id", "t", "y", "x1", "x2", "z", "yb", "yc", "ytob"]
    )


@pytest.fixture(scope="module")
def fitted():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return ws.PanelGls.from_formula(
            "y ~ x1 + x2", _frame(), entity="id", time="t", panels="correlated"
        ).fit()


@pytest.fixture(scope="module")
def sigma() -> np.ndarray:
    """The estimated Sigma, built the way the manual says: Sigma_ij = e_i'e_j / T."""

    d = _frame().sort_values(["id", "t"]).reset_index(drop=True)
    y = d["y"].to_numpy(dtype=float)
    design = np.column_stack([d["x1"], d["x2"], np.ones(len(d))])
    beta = np.linalg.lstsq(design, y, rcond=None)[0]
    residuals = (y - design @ beta).reshape(30, 6)
    return residuals @ residuals.T / 6.0


# ---------------------------------------------------------------- syminv itself
def test_syminv_is_not_the_pseudo_inverse(sigma) -> None:
    """The two differ by 21% in the coefficients, so using the wrong one is not cosmetic."""

    swept = syminv(sigma)
    pseudo = np.linalg.pinv(sigma)
    assert not np.allclose(swept, pseudo, rtol=1e-6, atol=1e-12)
    # A g2-inverse of a rank-6 matrix is rank 6, and so is the pseudo-inverse -- matching
    # rank is therefore NOT evidence of agreement, which is the trap the old code fell into.
    assert np.linalg.matrix_rank(swept) == 6
    assert np.linalg.matrix_rank(pseudo) == 6


def test_syminv_zeroes_whole_rows_and_columns(sigma) -> None:
    """That is what makes it a g2-inverse: the discarded directions are exactly zero."""

    swept = syminv(sigma)
    nonzero = [i + 1 for i in range(sigma.shape[0]) if abs(swept[i, i]) > 1e-12]
    assert nonzero == STATA_PIVOTS_1BASED


def test_syminv_satisfies_the_g2_identity_on_its_range(sigma) -> None:
    """``S Sigma S == S``; without it the "inverse" is an arbitrary matrix."""

    swept = syminv(sigma)
    assert np.max(np.abs(swept @ sigma @ swept - swept)) < 1e-10
    assert np.isclose(np.trace(swept @ sigma), 6.0, atol=1e-10)


def test_a_nonsingular_sigma_is_inverted_exactly() -> None:
    """The sweep must not disturb the well-posed case: there it has to agree with ``inv``."""

    rng = np.random.default_rng(7)
    base = rng.normal(size=(8, 8))
    matrix = base @ base.T + np.eye(8)
    assert np.allclose(syminv(matrix), np.linalg.inv(matrix), rtol=1e-10, atol=1e-12)


# ------------------------------------------------------- the fitted statistics
def test_coefficients_match_stata(fitted) -> None:
    """panel.md:36-38 -- this used to be 21% off on the slopes.

    ``PanelGls`` spells the intercept ``Intercept`` (patsy's spelling); Stata prints
    ``_cons``. The order below is westata's parameter order (``Intercept, x1, x2``) while
    ``STATA_B`` is in Stata's printed order (``x1, x2, _cons``), so the mapping is explicit
    rather than relying on the two happening to line up.
    """

    got = np.array(
        [float(fitted.params["x1"]), float(fitted.params["x2"]),
         float(fitted.params["Intercept"])]
    )
    assert np.allclose(got, STATA_B, rtol=1e-6, atol=1e-9), f"{got} vs {STATA_B}"


def test_standard_errors_match_stata(fitted) -> None:
    """panel.md:36-38 -- these were 126%/53%/339% off with the pseudo-inverse."""

    got = np.array(
        [float(fitted.bse["x1"]), float(fitted.bse["x2"]), float(fitted.bse["Intercept"])]
    )
    assert np.allclose(got, STATA_PRINTED_SE, rtol=1e-6, atol=1e-9), (
        f"{got} vs {STATA_PRINTED_SE}"
    )


def test_the_wald_statistic_matches_stata(fitted) -> None:
    assert float(fitted.e["chi2"]) == pytest.approx(STATA_CHI2, rel=1e-9)
    # The chi2 depends on e(V); pinning it catches an inverse that is "close enough" to
    # move the slopes into range while leaving the covariance wrong.
    assert float(fitted.e["n_cv"]) == STATA_N_CV
    assert float(fitted.e["df_pear"]) == STATA_DF_PEAR


def test_the_pivot_set_is_uniquely_identified(sigma) -> None:
    """EXACTLY ONE of the C(30,6) possible rank-6 pivot sets reproduces Stata.

    This is what separates "identified" from "fitted": if many pivot sets were close, the
    agreement above could be a coincidence of this dataset. It is not -- one set matches,
    and it is the one the sweep chooses.

    The scan is the expensive part (593,775 candidates), so the per-candidate work is
    reduced to the 6x6 inverse and a small normal-equation solve rather than going through
    ``PanelGls``; that keeps it near a minute instead of several, and it still tests the
    actual claim. ``pytest -m slow`` runs are the only place a longer version belongs.
    """

    d = _frame().sort_values(["id", "t"]).reset_index(drop=True)
    y = d["y"].to_numpy(dtype=float)
    design = np.column_stack([d["x1"], d["x2"], np.ones(len(d))])
    # (T x 3) per panel, so the normal equations are 6 small matrix products.
    xt = design.reshape(30, 6, 3)
    yt = y.reshape(30, 6)
    # Pre-compute the per-period cross products once: every candidate only re-weights them.
    # ``xtx[i, j, k]`` = X_i,k' X_j,k summed over nothing -- i.e. one period's outer product
    # -- and ``xty[i, j, k]`` = X_i,k' y_j,k (a 3-vector). Summing over k happens below.
    xtx = np.zeros((30, 30, 3, 3))
    xty = np.zeros((30, 30, 3))
    for k in range(6):
        block = xt[:, k]                       # (30, 3)
        xtx += block[:, None, :, None] * block[None, :, None, :]
        xty += block[:, None, :] * yt[None, :, k, None]

    matches = []
    for combo in itertools.combinations(range(30), 6):
        idx = np.array(combo)
        try:
            inverse = np.linalg.inv(sigma[np.ix_(idx, idx)])
        except np.linalg.LinAlgError:  # pragma: no cover - singular sub-block
            continue
        a = np.einsum("ij,ijkl->kl", inverse, xtx[np.ix_(idx, idx)])
        c = np.einsum("ij,ijk->k", inverse, xty[np.ix_(idx, idx)])
        beta = np.linalg.solve(a, c)
        if np.max(np.abs(beta - STATA_B) / np.abs(STATA_B)) < 1e-6:
            matches.append([i + 1 for i in combo])

    assert matches == [STATA_PIVOTS_1BASED], (
        f"expected exactly the Stata pivot set {STATA_PIVOTS_1BASED}, found {matches}"
    )


def test_the_warning_states_the_condition_without_claiming_agreement(fitted) -> None:
    """The warning must name the singularity and NOT call the result uniquely determined."""

    from westata.estimators.panel_iv import SingularSigmaWarning

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        ws.PanelGls.from_formula(
            "y ~ x1 + x2", _frame(), entity="id", time="t", panels="correlated"
        ).fit()
    messages = [
        str(w.message) for w in caught if issubclass(w.category, SingularSigmaWarning)
    ]
    assert messages, "the singular-Sigma warning disappeared"
    text = messages[0]
    assert "rank" in text and "generalized inverse" in text
    # It used to say the results are "NOT uniquely determined ... based on a pseudo-inverse",
    # which was true of the old implementation and must not survive the fix.
    assert "pseudo-inverse" not in text
