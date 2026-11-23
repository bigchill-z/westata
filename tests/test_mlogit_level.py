"""``mlogit ..., level(#)``: already correct -- measured, and it composes with ``rr``.

Section 5.6 listed ``level(#)`` together with ``rr`` under one ``❌``. ``rr`` was implemented in round 201; ``level``
turned out to already work, which this file records rather than re-implements.

MEASURED on StataNow 19.5, ``mlogit yo x, level(90)``::

    yo | Coefficient  Std. err.      z    P>|z|     [90% conf. interval]
    x  |  -.3240659   .1673016    -1.94   0.053    -.5992526   -.0488793
 _cons |  -.5783114   .1581444    -3.66   0.000    -.8384358   -.3181869

Ours reproduces every endpoint. The header also switches to ``[90% conf. interval]``.

THE COMBINATION IS THE INTERESTING CASE: ``mlogit yo x, rr level(90)`` must exponentiate the endpoints AND use 90%,
which is easy to get half-right -- a table can show "RRR" while quietly keeping the 95% bounds, or use 90% without
exponentiating. MEASURED arithmetic, verified directly rather than only against Stata: for ``x`` in equation 1,
``b = -0.3240659`` and ``se = 0.1673016``, so ``exp(b) = .7232026``, ``exp(b)*se = .1209929`` and the bounds are
``exp(b -/+ z(0.95)*se) = .549222 / .9522961``. Ours prints exactly those.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy import stats

import westata as ws

#: StataNow 19.5, `mlogit yo x, level(90)`, equation 1: (estimate, se, z, lo, hi).
STATA_LEVEL90 = {
    "x": (-0.3240659, 0.1673016, -1.94, -0.5992526, -0.0488793),
    "_cons": (-0.5783114, 0.1581444, -3.66, -0.8384358, -0.3181869),
}


def _frame(seed: int = 4401, n: int = 250) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    y = np.digitize(0.4 * x + rng.normal(size=n), bins=[-0.6, 0.6]).astype(float) + 1
    return pd.DataFrame({"yo": y, "x": x})


def _fit(**kwargs):
    return ws.MultinomialLogit.from_formula("yo ~ x", _frame()).fit(**kwargs)


def _equation_one_rows(text: str) -> dict[str, tuple[float, ...]]:
    """Rows of the FIRST equation block, keyed by variable -- stopping at the second heading."""

    rows: dict[str, tuple[float, ...]] = {}
    started = False
    for line in text.split("\n"):
        if "|" not in line:
            continue
        head, _, rest = line.partition("|")
        if not rest.strip():
            if started:
                break
            started = True
            continue
        if not started:
            continue
        pieces = rest.split()
        if len(pieces) < 5:
            continue
        try:
            values = tuple(float(piece) for piece in pieces[:5])
        except ValueError:
            continue
        # Columns are estimate, std. err., z, P>|z|, lo, hi -- SIX, not five. Slicing five put `p` where the lower
        # bound belongs and silently compared a p-value against an interval endpoint.
        rows[head.strip()] = values + ((float(pieces[5]),) if len(pieces) > 5 else ())
    return rows


def test_level_is_accepted() -> None:
    """Recorded for completeness: `level=` already worked, so this is a measurement, not a fix."""

    assert np.all(np.isfinite(np.asarray(_fit(level=0.90).params, dtype=float)))


def test_the_header_shows_the_requested_level() -> None:
    assert "[90% conf. interval]" in str(_fit(level=0.90).summary())
    assert "[95% conf. interval]" in str(_fit().summary())


def test_the_endpoints_match_stata() -> None:
    rows = _equation_one_rows(str(_fit(level=0.90).summary()))
    for name, expected in STATA_LEVEL90.items():
        assert rows[name][0] == pytest.approx(expected[0], rel=1e-6), name
        # Indices 4 and 5: lo and hi, after estimate/se/z/p.
        assert rows[name][4] == pytest.approx(expected[3], rel=1e-5), name
        assert rows[name][5] == pytest.approx(expected[4], rel=1e-5), name


def test_the_interval_width_scales_like_a_normal_interval() -> None:
    """95/90 = z(0.975)/z(0.95) = 1.1916. A level option that were accepted and ignored would give 1.0."""

    wider = np.asarray(_fit(level=0.95).conf_int(), dtype=float)
    narrower = np.asarray(_fit(level=0.90).conf_int(), dtype=float)
    ratio = float(np.nanmedian((wider[:, 1] - wider[:, 0]) / (narrower[:, 1] - narrower[:, 0])))
    assert ratio == pytest.approx(1.959964 / 1.644854, abs=2e-3)


def test_level_does_not_move_the_estimates() -> None:
    np.testing.assert_allclose(
        np.asarray(_fit(level=0.95).params, dtype=float),
        np.asarray(_fit(level=0.99).params, dtype=float),
        rtol=0.0,
        atol=0.0,
    )


def test_rr_and_level_compose() -> None:
    """THE COMBINATION. Both the RRR header AND the 90% bounds must be present -- half-right is the easy failure."""

    text = str(_fit(eform=True, level=0.90).summary())
    assert "RRR" in text
    assert "[90% conf. interval]" in text


def test_the_rr_interval_is_exp_of_the_untransformed_bounds() -> None:
    """Verified arithmetically rather than against Stata, so it holds independently of any transcription.

    b = -0.3240659, se = 0.1673016, z(0.95) for a 90% two-sided interval:
        exp(b)            = .7232026
        exp(b) * se       = .1209929
        exp(b - z*se)     = .549222
        exp(b + z*se)     = .9522961
    """

    result = _fit(eform=True, level=0.90)
    names = [str(n) for n in result.param_names]
    params = np.asarray(result.params, dtype=float)
    cov = np.asarray(result.cov_params(), dtype=float)
    index = names.index("1:x")
    b, se = float(params[index]), float(np.sqrt(cov[index, index]))
    z = float(stats.norm.ppf(0.5 + 0.90 / 2.0))
    expected = (float(np.exp(b)), float(np.exp(b) * se), float(np.exp(b - z * se)), float(np.exp(b + z * se)))
    text = str(result.summary())
    printed = [
        tuple(float(piece) for piece in line.split("|", 1)[1].split())
        for line in text.split("\n")
        if line.strip().startswith("x |") and "|" in line
    ][0]
    # SIX columns: ratio, se, z, p, lo, hi. Taking the first four and calling the third one a lower bound compared a
    # z statistic against an interval endpoint.
    assert len(printed) >= 6
    assert printed[0] == pytest.approx(expected[0], rel=1e-6)  # exp(b)
    assert printed[1] == pytest.approx(expected[1], rel=1e-6)  # exp(b)*se
    assert printed[4] == pytest.approx(expected[2], rel=1e-6)  # exp(b - z*se)
    assert printed[5] == pytest.approx(expected[3], rel=1e-6)  # exp(b + z*se)
