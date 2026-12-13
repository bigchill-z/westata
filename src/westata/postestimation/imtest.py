"""Information-matrix test: Stata's ``estat imtest``.

Transcribed from ``imtest.ado`` (StataNow 19.5, v2.1.5).  Two things are computed:

**White's original test** (``, white``)

.. code-block:: stata

    gen double `y' = `res'^2
    regress `y' `rhs' `rhs2'          // rhs2 = all centred x_i*x_j, i >= j
    return scalar chi2 = e(N) * e(r2)

**Cameron & Trivedi's decomposition** (the default)

.. code-block:: stata

    scalar `s2' = e(rss)/e(N)

    * heteroskedasticity
    gen `y' = (`res')^2 - `s2'
    gen `y2' = (`y')^2
    summ `y2'; scalar `uss' = r(sum)          // UNCENTERED sum of squares
    regress `y' `rhs' `rhs2'
    chi2_h = e(N)*(1 - e(rss)/`uss')

    * skewness  -- regressed on the plain regressors only
    gen `y' = (`res')^3 - 3*`s2'*`res'
    ... uss from y^2 ...
    regress `y' `RHS'
    chi2_s = e(N)*(1 - e(rss)/`uss')

    * kurtosis  -- regressed on a CONSTANT only
    gen `y' = (`res')^4 - 6*`s2'*(`res')^2 + 3*`s2'*`s2'
    ... uss from y^2 ...
    regress `y'
    chi2_k = e(N)*(1 - e(rss)/`uss')

    chi2_t = chi2_h + chi2_s + chi2_k

Three details decide whether the numbers match:

* ``s2`` is the **ML** residual variance ``e(rss)/e(N)``, not ``rss/(N-K)``.
* ``chi2`` uses ``1 - rss/uss`` with ``uss`` the **uncentred** sum of squares of
  the transformed residual, i.e. an uncentred R-squared.  Using the centred
  total gives a different statistic.
* The quadratic terms are **centred** (``(x_i - mean_i)(x_j - mean_j)``) before
  entering the auxiliary regression.  Centring "does not affect the
  decomposition" per the ado's own comment, but it does affect the numerics.

``imtest`` refuses weighted data and ``cluster()``, and requires ``regress``.
"""

from __future__ import annotations

from itertools import combinations_with_replacement
from typing import Any, Sequence

import numpy as np
from scipy import stats

from westata.postestimation.vce_labels import is_robust
from westata.postestimation.names import is_constant_name

#: The constant-name test lives in `names.py` (R6.1).  It used to be redefined in
#: eleven modules with four subtly different spellings, one of which could never match.
_is_constant = is_constant_name

__all__ = ["ImTestResults", "estat_imtest"]




class ImTestResults:
    """Cameron & Trivedi's IM-test decomposition, optionally White's test.

    Returned by :func:`estat_imtest`. The fields mirror Stata's
    ``r(chi2_h)``/``r(chi2_s)``/``r(chi2_k)`` and ``r(chi2_t)``.

    Attributes
    ----------
    heteroskedasticity : float
        Heteroskedasticity component, ``e(N)*(1 - rss/uss)``.
    skewness : float
        Skewness component; its auxiliary regression uses the plain regressors.
    kurtosis : float
        Kurtosis component; its auxiliary regression uses a constant only.
    df_heteroskedasticity : float
        Degrees of freedom of the heteroskedasticity component.
    df_skewness : float
        Degrees of freedom of the skewness component.
    df_kurtosis : float
        Degrees of freedom of the kurtosis component; always 1.
    total : float
        ``heteroskedasticity + skewness + kurtosis`` (Stata's ``r(chi2_t)``).
    df_total : float
        Sum of the three component degrees of freedom.
    white : float or None
        White's original test statistic; ``None`` unless requested.
    white_df : float or None
        Degrees of freedom of White's test; ``None`` unless requested.
    white_pvalue : float or None
        Upper-tail chi-square p-value of White's test; ``None`` unless requested.

    See Also
    --------
    estat_imtest : Compute this result.
    estat_hettest : Breusch-Pagan / Cook-Weisberg heteroskedasticity test.

    Notes
    -----
    Corresponds to Stata's ``estat imtest`` (``imtest.ado``). All statistics
    were measured against captured StataNow 19.5 output; computations use double
    precision, matching ``estat imtest, white double`` to machine precision and
    the default (FLOAT) ``, white`` to about 1e-8.

    Examples
    --------
    Pseudocode (not executed)::

        res = estat_imtest(model, white=True)  # Stata: estat imtest, white
        res.total, res.df_total, res.white_pvalue
    """

    __slots__ = (
        "heteroskedasticity",
        "skewness",
        "kurtosis",
        "df_heteroskedasticity",
        "df_skewness",
        "df_kurtosis",
        "total",
        "df_total",
        "white",
        "white_df",
        "white_pvalue",
    )

    def __init__(
        self,
        *,
        heteroskedasticity: float,
        skewness: float,
        kurtosis: float,
        df_heteroskedasticity: float,
        df_skewness: float,
        df_kurtosis: float,
        white: float | None = None,
        white_df: float | None = None,
    ) -> None:
        self.heteroskedasticity = float(heteroskedasticity)
        self.skewness = float(skewness)
        self.kurtosis = float(kurtosis)
        self.df_heteroskedasticity = float(df_heteroskedasticity)
        self.df_skewness = float(df_skewness)
        self.df_kurtosis = float(df_kurtosis)
        self.total = float(heteroskedasticity + skewness + kurtosis)
        self.df_total = float(
            df_heteroskedasticity + df_skewness + df_kurtosis
        )
        self.white = None if white is None else float(white)
        self.white_df = None if white_df is None else float(white_df)
        self.white_pvalue = (
            None
            if self.white is None
            else float(stats.chi2.sf(self.white, self.white_df))
        )

    def _pvalue(self, statistic: float, df: float) -> float:
        return float(stats.chi2.sf(statistic, df)) if df > 0 else float("nan")

    def __repr__(self) -> str:
        return (
            f"<ImTestResults total chi2({self.df_total:g})={self.total:.4f} "
            f"p={self._pvalue(self.total, self.df_total):.4f}>"
        )

    def __str__(self) -> str:
        # Layout measured from StataNow 19.5 (imtest.ado:157-184): a full 50-wide
        # rule opens the table, the header rule spans 21 + "+" + 28, and the
        # closing rule is the FULL width again -- not a second header rule.  The
        # previous version omitted the opening and closing full rules.
        rule = "-" * 50
        lines = []
        if self.white is not None:
            # ``imtest.ado:152`` prints this block through ``_di_chi2test``,
            # whose layout is the compact 4-space / single-space form below --
            # NOT the wide ``label<pad>=value`` form used elsewhere.
            lines.extend(
                [
                    "",
                    "White's test",
                    "H0: Homoskedasticity",
                    "Ha: Unrestricted heteroskedasticity",
                    "",
                    f"    chi2({self.white_df:g}) = {self.white:>6.2f}",
                    f"Prob > chi2 = {self.white_pvalue:.4f}",
                ]
            )
        # Captured byte-for-byte from a live `estat imtest` on grilic in round 193. TWELVE lines,
        # with a blank line after the title, THREE 50-character rules, and a 21+'+'+28 separator:
        #
        #   (blank)
        #   Cameron & Trivedi's decomposition of IM-test
        #   (blank)
        #   --------------------------------------------------
        #                 Source |       chi2     df         p
        #   ---------------------+----------------------------
        #     Heteroskedasticity |      21.54     18    0.2532
        #               Skewness |      14.67      5    0.0119
        #               Kurtosis |       3.68      1    0.0551
        #   ---------------------+----------------------------
        #                  Total |      39.88     24    0.0220
        #   --------------------------------------------------
        #
        # The comment this replaces claimed "FIVE lines, no full-width rules and no blank lines"
        # and blamed a previous version for adding them. The rules and blank lines ARE in the live
        # output; that earlier version had the right structure and was removed for the wrong
        # reason. Same pattern as estat ic in round 191.
        lines.extend(
            [
                "",
                "Cameron & Trivedi's decomposition of IM-test",
                "",
                "-" * 50,
                f"{'Source':>20} |{'chi2':>11}{'df':>7}{'p':>10}",
                "-" * 21 + "+" + "-" * 28,
            ]
        )
        rows = (
            ("Heteroskedasticity", self.heteroskedasticity, self.df_heteroskedasticity),
            ("Skewness", self.skewness, self.df_skewness),
            ("Kurtosis", self.kurtosis, self.df_kurtosis),
        )
        split_rule = "-" * 21 + "+" + "-" * 28
        for label, statistic, df in rows:
            lines.append(
                f"{label:>20} |{statistic:>11.2f}{df:>7.0f}"
                f"{self._pvalue(statistic, df):>10.4f}"
            )
        # A separator before the Total row and a full rule after it, both from the capture.
        lines.append(split_rule)
        lines.append(
            f"{'Total':>20} |{self.total:>11.2f}{self.df_total:>7.0f}"
            f"{self._pvalue(self.total, self.df_total):>10.4f}"
        )
        lines.append("-" * 50)
        return "\n".join(lines)

    def to_dict(self) -> dict[str, float]:
        """Stata's ``r()`` scalars."""

        payload = {
            "chi2_h": self.heteroskedasticity,
            "df_h": self.df_heteroskedasticity,
            "chi2_s": self.skewness,
            "df_s": self.df_skewness,
            "chi2_k": self.kurtosis,
            "df_k": self.df_kurtosis,
            "chi2_t": self.total,
            "df_t": self.df_total,
        }
        if self.white is not None:
            payload["chi2"] = self.white
            payload["df"] = float(self.white_df)
        return payload


def _uncentred_chi2(y: np.ndarray, design: np.ndarray) -> tuple[float, float]:
    """``N*(1 - rss/uss)`` and the design's EFFECTIVE slope count.

    ``uss`` is the UNCENTRED sum of squares of ``y``, matching
    ``summarize y2; scalar uss = r(sum)`` in the ado.

    The degrees of freedom are ``e(df_m)`` of the auxiliary regression, which is
    the design's RANK minus one -- not the nominal column count.  The difference
    is not academic: the ``rhs2`` block contains ``x_i^2`` for every regressor,
    and an indicator variable satisfies ``x^2 == x``, so its square is exactly
    collinear with the regressor itself.  Stata's ``_regress`` drops it and
    reports the reduced ``e(df_m)``; a code path that counts columns instead
    reports one degree of freedom too many and a too-large p-value.

    Measured on ``regress mpg weight foreign``: Stata's White test reports
    ``df = 4``, not the 5 that six nominal auxiliary columns would imply.
    """

    coefficients, *_ = np.linalg.lstsq(design, y, rcond=None)
    resid = y - design @ coefficients
    rss = float(resid @ resid)
    uss = float(y @ y)
    # The rank decides the degrees of freedom, exactly as _regress does.
    rank = int(np.linalg.matrix_rank(design))
    df = float(rank - 1)
    if uss <= 0.0:
        return float("nan"), df
    return float(y.size * (1.0 - rss / uss)), df


def estat_imtest(
    result: Any,
    *,
    white: bool = False,
    design: Any = None,
) -> ImTestResults:
    """Cameron & Trivedi's information-matrix test; Stata ``estat imtest``.

    Computes the default heteroskedasticity/skewness/kurtosis decomposition of
    ``imtest.ado``; ``white=True`` adds White's original test (Stata's
    ``, white``). Option mapping: Stata ``, white`` becomes ``white=True``; the
    auxiliary design can be supplied as ``design=`` rather than read from
    ``result.design_matrix``. Weights and ``cluster()`` are refused, as
    ``imtest.ado:18-25`` refuses them.

    Parameters
    ----------
    result : fitted linear result
        A ``regress`` fit carrying residuals and ``e(rss)``/``e(N)``.
    white : bool, default=False
        Also compute White's original test (Stata's ``, white``).
    design : (matrix, names) tuple or None, optional
        Auxiliary design including the constant. ``None`` uses
        ``result.design_matrix``.

    Returns
    -------
    ImTestResults
        ``heteroskedasticity``, ``skewness``, ``kurtosis`` with their ``df_*``;
        ``total``/``df_total``; and ``white``/``white_df``/``white_pvalue`` when
        requested. ``to_dict()`` gives Stata's ``r()`` scalars.

    Raises
    ------
    NotImplementedError
        For a model other than ``regress`` (``imtest.ado:13-17``).
    ValueError
        For weighted data, a clustered VCE, a model with no covariates, or when
        the design was not retained.

    See Also
    --------
    estat_hettest : Breusch-Pagan / Cook-Weisberg heteroskedasticity test.

    Notes
    -----
    Mirrors Stata's ``estat imtest`` (``imtest.ado``). Stata computes in FLOAT
    by default (``imtest.ado:35``); this module computes in double precision,
    agreeing with ``estat imtest, white double`` to machine precision and with
    the default to about 1e-8 (measured on ``regress mpg weight foreign``:
    ``9.794147910432786`` against ``9.794148277797737``). Degrees of freedom
    follow the auxiliary design's RANK, as Stata's ``_regress`` does. Both
    precision columns are recorded in
    ``tests/conformance/stata_fixtures/imtest_auto.json``.

    Examples
    --------
    Pseudocode (not executed)::

        model = Regress.from_formula("y ~ x1 + x2", data).fit()
        res = estat_imtest(model, white=True)  # Stata: estat imtest, white
        res.total, res.white_pvalue
    """

    model_name = str(getattr(result, "model_name", "") or "").strip().lower()
    if model_name != "regress":
        raise NotImplementedError(
            "imtest is only possible after regress: imtest.ado:13-17 rejects "
            f"every other e(cmd); got {model_name or 'an unnamed model'!r}"
        )

    cov_type = str(getattr(result, "cov_type", "nonrobust")).strip().lower()
    if is_robust(cov_type):
        raise ValueError(
            "imtest does not support weighted or clustered estimation: "
            f"imtest.ado:18-25 rejects e(wtype) and e(clustvar); got {cov_type}"
        )

    if design is None:
        design = getattr(result, "design_matrix", None)
    if design is None:
        raise ValueError(
            "estat imtest needs the estimation design, which this result did "
            "not retain; refit with a from_formula constructor"
        )
    matrix_raw, raw_names = design
    matrix = np.asarray(matrix_raw, dtype=float)
    names = [str(name) for name in raw_names]

    resid = np.asarray(result.resid, dtype=float).reshape(-1)
    n = resid.size
    if matrix.shape[0] != n:
        raise ValueError(
            f"the design has {matrix.shape[0]} rows but there are {n} residuals"
        )

    slope_columns = [j for j in range(len(names)) if not _is_constant(names[j])]
    if not slope_columns:
        raise ValueError("(imtest not allowed without covariates)")

    slopes = matrix[:, slope_columns]
    has_constant = len(slope_columns) != len(names)

    def _with_constant(block: np.ndarray) -> np.ndarray:
        if has_constant:
            return np.column_stack([np.ones(n), block])
        return block

    # rhs2: centred cross-products (x_i - mean_i)(x_j - mean_j) for j <= i.
    centred = slopes - slopes.mean(axis=0)
    columns = []
    for i, j in combinations_with_replacement(range(centred.shape[1]), 2):
        columns.append(centred[:, i] * centred[:, j])
    rhs2 = np.column_stack(columns) if columns else np.empty((n, 0))

    # s2 is the ML residual variance.
    s2 = float(resid @ resid) / n

    # --- White's original test -------------------------------------------
    # ``imtest.ado:99-106``: regress the SQUARED residual on ``rhs rhs2`` and
    # report ``e(N)*e(r2)`` with ``e(df_m)``.  ``e(r2)`` is the CENTRED R-squared
    # of that regression, and ``e(df_m)`` is its rank minus one -- the same
    # rank rule the decomposition uses, which is why an indicator's squared
    # column being dropped moves the df.
    white_stat = None
    white_df = None
    if white:
        target = resid**2
        design_full = _with_constant(np.column_stack([slopes, rhs2]))
        coefficients, *_ = np.linalg.lstsq(design_full, target, rcond=None)
        fitted = design_full @ coefficients
        rss = float((target - fitted) @ (target - fitted))
        centred_total = float((target - target.mean()) @ (target - target.mean()))
        r2 = 1.0 - rss / centred_total if centred_total > 0 else float("nan")
        white_stat = float(n * r2)
        white_df = float(int(np.linalg.matrix_rank(design_full)) - 1)

    # --- decomposition ----------------------------------------------------
    # heteroskedasticity: regress on slopes AND their cross-products
    y_h = resid**2 - s2
    chi2_h, df_h = _uncentred_chi2(
        y_h, _with_constant(np.column_stack([slopes, rhs2]))
    )

    # skewness: regress on the plain regressors
    y_s = resid**3 - 3.0 * s2 * resid
    chi2_s, df_s = _uncentred_chi2(y_s, _with_constant(slopes))

    # kurtosis: regress on a constant only
    y_k = resid**4 - 6.0 * s2 * resid**2 + 3.0 * s2 * s2
    if has_constant:
        design_k = np.ones((n, 1))
    else:  # pragma: no cover - a model without a constant still needs an intercept
        design_k = np.ones((n, 1))
    chi2_k, _ = _uncentred_chi2(y_k, design_k)

    return ImTestResults(
        heteroskedasticity=chi2_h,
        skewness=chi2_s,
        kurtosis=chi2_k,
        df_heteroskedasticity=df_h,
        df_skewness=df_s,
        df_kurtosis=1.0,
        white=white_stat,
        white_df=white_df,
    )
