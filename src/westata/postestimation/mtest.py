"""Multiple-testing adjustment for ``estat hettest, mtest()``.

Transcribed from ``hettest.ado:160-190`` and ``_mtest.ado``.

``hettest`` with ``mtest()`` runs ONE auxiliary regression per regressor
(``hettest.ado:170-176``):

.. code-block:: stata

    foreach v of local varlist {
        qui _regress `ui' `v' `wgt' if `touse'
        mat `mtest'[`i',1] = e(mss)/2        // statistic
        mat `mtest'[`i',2] = e(df_m)         // df
        mat `mtest'[`i',3] = chi2tail(e(df_m), e(mss)/2)
    }

then adjusts the p-values with ``_mtest adjust``.  The three methods
(``_mtest.ado:189-210``):

.. code-block:: stata

    * Bonferroni
    adjp[i] = min(1, m * p[i])

    * Sidak
    adjp[i] = 1 - (1 - p[i])^m

    * Holm  (_mtest.ado:266-296)
    order = order(p, 1)                 // ascending
    pa = p; m = k
    o1 = order[1]
    pa[o1] = min(p[o1] * m, 1)
    for i = 2..k:
        m--
        oi = order[i]
        pa[oi] = min(p[oi] * m, 1)
        if pa[oi] < pa[o1]: pa[oi] = pa[o1]     // enforce monotonicity
        o1 = oi

The Holm step is the one that is easy to get wrong: the multiplier decreases as
the rank increases, AND the result is forced to be monotone non-decreasing along
the sorted order (Stata compares against the *previous* adjusted value, not the
previous raw p-value).

``mtest()`` is incompatible with ``iid`` and ``fstat``
(``hettest.ado:49-61`` rejects both combinations).
"""

from __future__ import annotations

from typing import Any, Sequence

import numpy as np
from scipy import stats

__all__ = ["MTestResults", "adjust_pvalues", "MTEST_METHODS"]

#: The values ``_mtest.ado:84`` accepts.
MTEST_METHODS = ("bonferroni", "holm", "sidak", "noadjust")


def adjust_pvalues(pvalues: Sequence[float], method: str) -> np.ndarray:
    """Adjust a family of p-values with Stata's ``_mtest`` methods.

    Parameters
    ----------
    pvalues : sequence of float
        Raw p-values, one per test.
    method : {'bonferroni', 'holm', 'sidak', 'noadjust'}
        The Stata ``_mtest`` adjustment. Enum source:
        ``westata.postestimation.mtest.MTEST_METHODS``.

    Returns
    -------
    numpy.ndarray
        Adjusted p-values (float) in the SAME order as the input.

    Raises
    ------
    ValueError
        For an unknown method.

    Notes
    -----
    ``noadjust`` returns the raw values, which is what ``_mtest.ado:212`` does
    when no method is requested.

    Examples
    --------
    Pseudocode (not executed)::

        adjusted = adjust_pvalues([0.01, 0.04, 0.03], "bonferroni")
        # Stata: estat hettest, mtest(bonferroni)
    """

    key = str(method).strip().lower()
    if key not in MTEST_METHODS:
        raise ValueError(
            f"mtest() method {method!r} is not supported; Stata's _mtest accepts "
            + ", ".join(MTEST_METHODS)
        )
    raw = np.asarray(pvalues, dtype=float).reshape(-1)
    count = raw.size
    if count == 0:
        return raw.copy()

    if key == "noadjust":
        return raw.copy()

    if key == "bonferroni":
        # adjp[i] = min(1, m * p[i])
        return np.minimum(1.0, count * raw)

    if key == "sidak":
        # adjp[i] = 1 - (1 - p[i])^m
        return 1.0 - np.power(1.0 - raw, count)

    # Holm: step-down with a monotonicity floor.
    adjusted = raw.copy()
    order = np.argsort(raw, kind="stable")
    multiplier = count
    previous = None
    for position in order:
        value = min(raw[position] * multiplier, 1.0)
        if previous is not None and value < previous:
            # ``_mtest_holm`` clamps to the previous adjusted value so the
            # sequence is non-decreasing in sorted order.
            value = previous
        adjusted[position] = value
        previous = value
        multiplier -= 1
    return adjusted


class MTestResults:
    """Per-variable heteroskedasticity tests from Stata's ``estat hettest, mtest()``.

    Attributes
    ----------
    table : pandas.DataFrame
        DataFrame indexed by variable with columns ``chi2``, ``df``, ``p`` and,
        when an adjustment was applied, ``adjustp``.
    method : {'bonferroni', 'holm', 'sidak', 'noadjust'}
        The adjustment method used, or ``"noadjust"``. Enum source:
        ``westata.postestimation.mtest.MTEST_METHODS``.

    See Also
    --------
    adjust_pvalues : Adjust a family of p-values with Stata's ``_mtest`` methods.
    estat_hettest : Return this object when ``mtest`` is requested.

    Notes
    -----
    Produced by Stata's ``estat hettest, mtest()`` (``hettest.ado`` /
    ``_mtest.ado``); ``to_frame()`` gives the per-variable table.  The
    adjustment formulas were transcribed from the ado, not independently
    measured against Stata here.

    Examples
    --------
    Pseudocode (not executed)::

        model = Regress.from_formula("y ~ x1 + x2", data).fit()
        res = estat_hettest(model, rhs=True, mtest="holm")  # Stata: estat hettest, rhs mtest(holm)
        res.table
    """

    __slots__ = ("table", "method")

    def __init__(self, table: Any, method: str) -> None:
        self.table = table
        self.method = str(method)

    def __repr__(self) -> str:
        return (
            f"<MTestResults {len(self.table)} variables, "
            f"method={self.method!r}>"
        )

    def __str__(self) -> str:
        header = (
            f"{'Variable':<16}|{'chi2':>10}{'df':>6}{'p':>10}"
            + (f"{'adjustp':>10}" if self.method != "noadjust" else "")
        )
        lines = ["", f"Multiple testing adjustment: {self.method}", header]
        lines.append("-" * len(header))
        for name, row in self.table.iterrows():
            line = (
                f"{str(name):<16}|{row['chi2']:>10.2f}{row['df']:>6.0f}"
                f"{row['p']:>10.4f}"
            )
            if self.method != "noadjust":
                line += f"{row['adjustp']:>10.4f}"
            lines.append(line)
        return "\n".join(lines)

    def to_frame(self) -> Any:
        """The tests as a ``nvar x 3`` (or ``x 4``) frame."""

        return self.table

    def to_matrix(self) -> np.ndarray:
        """Stata's ``r(mtest)`` matrix: ``nvar x 3`` of statistic, df, p.

        With an adjustment the matrix gains a fourth column, exactly as
        ``_mtest adjust ..., append`` appends one (``hettest.ado:186-187``).
        """

        columns = ["chi2", "df", "p"]
        if self.method != "noadjust" and "adjustp" in self.table.columns:
            columns.append("adjustp")
        return self.table[columns].to_numpy(dtype=float)

    def to_dict(self) -> dict[str, dict[str, float]]:
        payload = {
            str(name): {
                "chi2": float(row["chi2"]),
                "df": float(row["df"]),
                "p": float(row["p"]),
            }
            for name, row in self.table.iterrows()
        }
        if self.method != "noadjust" and "adjustp" in self.table.columns:
            for name in payload:
                payload[name]["adjustp"] = float(self.table.loc[name, "adjustp"])
        return payload


def mtest_statistics(
    residuals_squared_ui: np.ndarray,
    design: np.ndarray,
    names: Sequence[str],
    weights: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Run the per-regressor auxiliary regressions of ``hettest.ado:170-176``.

    Each regressor gets its OWN simple regression of the scaled squared
    residual ``ui`` on that single column, and the statistic is that
    regression's ``e(mss)/2`` -- not the statistic from the full model.

    ``weights`` is the estimation weight vector: the ado passes ``wgt`` to every
    one of these regressions (``hettest.ado:176``), so a weighted fit's family
    uses weighted ``e(mss)`` too.  Omitting it leaves the family unweighted while
    the simultaneous test is weighted -- two statistics from one fit that no
    longer describe the same test.

    Returns ``(statistics, dfs, pvalues)``.
    """

    ui = np.asarray(residuals_squared_ui, dtype=float).reshape(-1)
    matrix = np.asarray(design, dtype=float)
    w = None if weights is None else np.asarray(weights, dtype=float).reshape(-1)
    statistics: list[float] = []
    dfs: list[float] = []
    pvalues: list[float] = []

    for column in range(matrix.shape[1]):
        single = matrix[:, column : column + 1]
        # Add a constant, as _regress would.
        single = np.column_stack([np.ones(ui.size), single])
        if w is None:
            coefficients, *_ = np.linalg.lstsq(single, ui, rcond=None)
            resid = ui - single @ coefficients
            rss = float(resid @ resid)
            centred = ui - ui.mean()
            tss = float(centred @ centred)
        else:
            root = np.sqrt(w)
            coefficients, *_ = np.linalg.lstsq(
                single * root[:, None], ui * root, rcond=None
            )
            resid = ui - single @ coefficients
            rss = float((w * resid * resid).sum())
            mean_w = float((w * ui).sum() / w.sum())
            tss = float((w * (ui - mean_w) ** 2).sum())
        mss = tss - rss
        statistic = mss / 2.0
        df = float(single.shape[1] - 1)
        statistics.append(float(statistic))
        dfs.append(df)
        pvalues.append(float(stats.chi2.sf(statistic, df)) if df > 0 else float("nan"))

    return (
        np.asarray(statistics, dtype=float),
        np.asarray(dfs, dtype=float),
        np.asarray(pvalues, dtype=float),
    )
