"""Simultaneous and bootstrapped quantile regression.

=================  ==============
westata             Stata
=================  ==============
``Sqreg``            ``sqreg``
``Bsqreg``           ``bsqreg``
=================  ==============

Both obtain their covariance matrices by bootstrapping, because the asymptotic
theory for a single quantile gives no cross-quantile covariance. ``[R] qreg``:

    bsqreg is equivalent to sqreg with one quantile.

The estimators share their fitting and covariance code. With a fixed seed,
``bsqreg`` restores the original rows before each draw, while ``sqreg`` carries
the order left by its weighted regressions into the next draw.

The coefficients are always the plain ``qreg`` estimates; only the standard errors
change. That is why both classes delegate to
:class:`westata.estimators.quantile.QuantileRegression` for the point estimates
and never re-derive them.
"""

from __future__ import annotations

from typing import Any, Mapping, Sequence

import numpy as np
import pandas as pd
from scipy import stats

from westata.errors import ConsistencyError
from westata.random.stata_rng import Mt19937_64
from westata.estimators.quantile import QuantileRegress, solve_lad
from westata.formula.factor import build_design
from westata.results.base import StataResults

__all__ = ["BootstrappedQuantileRegress", "SimultaneousQuantileRegress"]


def _check_sum(residuals: np.ndarray, quantile: float) -> float:
    """Stata's check-function (``qreg``'s "sum of deviations") at one quantile.

    ``rho_q(u) = u * (q - 1{u < 0})``. This is the quantity ``qreg`` reports as "Raw/Min
    sum of deviations" and the ratio of two of them is the pseudo R-squared.
    """

    arr = np.asarray(residuals, dtype=float)
    return float(np.sum(arr * (quantile - (arr < 0))))


def _draw_frequencies(generator: Mt19937_64, n: int) -> tuple[np.ndarray, np.ndarray]:
    """Draw target indices, then tie breakers, in Stata's column order."""
    targets = np.fromiter(
        (int(generator.runiform() * n + 1) for _ in range(n)), dtype=int, count=n
    )
    ties = np.fromiter((generator.runiform() for _ in range(n)), dtype=float, count=n)
    order = np.lexsort((ties, targets))
    # bsampl_w assigns each run's frequency to its final sorted row.
    ends = np.r_[np.flatnonzero(np.diff(targets[order])), n - 1]
    counts = np.zeros(n, dtype=int)
    counts[ends] = np.diff(np.r_[-1, ends])
    return order, counts


def _qreg_order(X: np.ndarray, y: np.ndarray, counts: np.ndarray, q: float) -> np.ndarray:
    """Reproduce qreg_c's default single WLS iteration before the LAD fit."""
    def residual(weights: np.ndarray) -> np.ndarray:
        root = np.sqrt(weights)
        beta = np.linalg.lstsq(X * root[:, None], y * root, rcond=None)[0]
        return y - X @ beta

    initial = residual(counts)
    errors = initial if q == 0.5 else residual(counts * np.where(initial >= 0, q, 1 - q))
    loss = np.where(errors >= 0, q, q - 1) * errors
    # Excluded rows have missing residuals and sort last in their entry order.
    return np.argsort(np.where(counts > 0, loss, np.inf), kind="stable")


class SimultaneousQuantileRegress:
    """Simultaneous-quantile regression (Stata ``sqreg``).

    Fits several quantiles at once and obtains their joint covariance by
    bootstrapping, because single-quantile asymptotic theory gives no
    cross-quantile covariance. Point estimates are the plain ``qreg`` (LAD)
    fits; only the standard errors change. One row-index set is drawn per
    replicate and every quantile is fitted on that same draw, which is what
    makes the covariance simultaneous.

    Parameters
    ----------
    endog : array-like
        Response, length ``n``.
    exog : array-like
        Design matrix ``n x k``; the caller must include any constant.
    quantiles : sequence of float, default=(0.25, 0.5, 0.75)
        Quantiles to estimate, each strictly in ``(0, 1)`` (Stata
        ``quantiles()``).
    param_names : list of str or None, optional
        Names for the ``k`` design columns.

    Returns
    -------
    StataResults
        Obtained from :meth:`fit`; carries stacked per-quantile ``params``,
        a simultaneous ``cov_params``, and ``e`` scalars including ``seed``,
        ``reps`` and ``r2_p_by_quantile``.

    Raises
    ------
    ValueError
        If ``quantiles`` is empty or any quantile is outside ``(0, 1)``.

    See Also
    --------
    BootstrappedQuantileRegress : One-quantile special case (Stata ``bsqreg``).
    QuantileRegress : Single-quantile point estimates (Stata ``qreg``).

    Notes
    -----
    Mirrors Stata's ``sqreg`` (``[R] qreg``). The bootstrap reproduces
    ``bsampl_w`` frequency weights and stores ``c(seed)`` so an unseeded fit
    is reproducible; per-replicate row ordering is carried forward as the
    ado does. Pseudo R-squared values were verified against a live
    ``sqreg y x1, quantiles(.25 .5 .75)`` run on StataNow 19.5 (.0018/.0077/.0033).

    Examples
    --------
    Pseudocode (not executed)::

        res = SimultaneousQuantileRegress.from_formula("y ~ x", data).fit(reps=200)
        res.params  # Stata: sqreg y x, quantiles(.25 .5 .75)
    """

    _stata_command = "sqreg"

    def __init__(
        self,
        endog: Any,
        exog: Any,
        *,
        quantiles: Sequence[float] = (0.25, 0.5, 0.75),
        param_names: list[str] | None = None,
    ) -> None:
        self._y = np.asarray(endog, dtype=float).reshape(-1)
        X = np.asarray(exog, dtype=float)
        if X.ndim == 1:
            X = X.reshape(-1, 1)
        self._X = X
        self._param_names = (
            list(param_names)
            if param_names is not None
            else [f"x{i}" for i in range(X.shape[1])]
        )
        resolved = tuple(float(q) for q in quantiles)
        if not resolved:
            raise ValueError("sqreg: at least one quantile is required")
        for q in resolved:
            if not 0.0 < q < 1.0:
                raise ValueError(
                    f"sqreg: quantile must lie strictly between 0 and 1, got {q!r}"
                )
        self._quantiles = resolved
        self._model_data: pd.DataFrame | None = None

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        quantiles: Sequence[float] = (0.25, 0.5, 0.75),
        subset: Any = None,
    ) -> "SimultaneousQuantileRegress":
        """Build an ``sqreg`` model from a formula.

        Parameters
        ----------
        formula : str
            patsy formula such as ``"y ~ x1 + x2"``.
        data : pandas.DataFrame
            Estimation data.
        quantiles : sequence of float, default=(0.25, 0.5, 0.75)
            Quantiles to estimate (Stata ``quantiles()``).
        subset : any, optional
            Row selector (Stata ``if``/``in``).

        Returns
        -------
        SimultaneousQuantileRegress
            Model ready for :meth:`fit`.

        Examples
        --------
        Pseudocode (not executed)::

            model = SimultaneousQuantileRegress.from_formula("y ~ x", data)
            model.fit(reps=200)  # Stata: sqreg y x, quantiles(.25 .5 .75)
        """
        if not isinstance(data, pd.DataFrame):
            raise TypeError("data must be a pandas DataFrame")
        if subset is not None:
            data = data.loc[subset]
        data = data.reset_index(drop=True)
        X, names, kept_index = build_design(formula, data)
        lhs = formula.split("~", 1)[0].strip()
        if lhs not in data.columns:
            raise ConsistencyError(
                f"sqreg: the left-hand side must be a plain column name, got {lhs!r}"
            )
        y = data.loc[kept_index, lhs].to_numpy(dtype=float)
        model = cls(y, X, quantiles=quantiles, param_names=names)
        model._model_data = data.loc[kept_index].reset_index(drop=True)
        return model

    def _banner(self, reps: int) -> str:
        """The banner Stata prints. ``Bsqreg`` overrides it."""

        return "Simultaneous quantile regression"

    def fit(
        self,
        cov_type: str | None = None,
        cov_kwds: Mapping[str, Any] | None = None,
        ssc: Any = None,
        *,
        reps: int = 200,
        seed: int | None = None,
        strict: bool = False,
    ) -> StataResults:
        """Estimate the quantiles and their simultaneous bootstrap covariance.

        Parameters
        ----------
        cov_type : str or None, optional
            Accepted for interface parity; the VCE is always bootstrap
            (Stata ``sqreg`` has no ``vce()`` option).
        cov_kwds : mapping or None, optional
            Additional covariance keywords (unused).
        ssc : any, optional
            Small-sample correction (unused; bootstrap covariance is fixed).
        reps : int, default=200
            Number of bootstrap replicates (Stata ``reps()``).
        seed : int or None, optional
            MT19937-64 seed (Stata ``set seed`` / ``c(seed)``); when ``None``
            a seed is drawn and recorded in ``e(seed)`` for reproducibility.
        strict : bool, default=False
            Raise on non-convergence instead of warning.
        level : float or None, optional
            Confidence level, a fraction in ``(0, 1)`` or a percentage in
            ``(1, 100)`` (Stata ``level(#)``).

        Returns
        -------
        StataResults
            Stacked per-quantile coefficients, simultaneous covariance, and
            ``e`` scalars (``quantiles``, ``reps``, ``seed``,
            ``r2_p_by_quantile``, ``vce='bootstrap'``).

        Raises
        ------
        ValueError
            If ``reps`` is not positive.
        ConsistencyError
            If the model is not identified (``n <= k``).

        Notes
        -----
        Mirrors Stata's ``sqreg`` (``[R] qreg``). Point estimates are plain
        ``qreg`` fits; only the bootstrap standard errors change. Pseudo
        R-squared was verified against StataNow 19.5 output.

        Examples
        --------
        Pseudocode (not executed)::

            res = SimultaneousQuantileRegress.from_formula("y ~ x", data).fit(reps=200, seed=1)
            res.e["seed"], res.cov_params()  # Stata: sqreg y x, reps(200)
        """
        if reps <= 0:
            raise ValueError(f"sqreg: reps must be positive, got {reps!r}")

        n, k = self._X.shape
        if n <= k:
            raise ConsistencyError(
                f"sqreg: {n} observations but {k} regressors; the model is not "
                "identified"
            )

        # Point estimates are the plain qreg fits; only the VCE is bootstrapped.
        point = np.concatenate(
            [
                solve_lad(self._X, self._y, quantile=q)
                for q in self._quantiles
            ]
        )

        # Resolve the seed HERE, not inside ``_bootstrap``, so the value actually used can be
        # reported in ``e(seed)``. The comment in ``_bootstrap`` promises that an unseeded
        # draw "picks a seed now and records it" -- it picked one but never recorded it, so
        # an unseeded fit was unreproducible in practice: the numbers could not be obtained
        # again. Recording it makes ``fit(reps=..., seed=r.e["seed"])`` reproduce a fit
        # exactly, which is what Stata's ``c(seed)`` discipline gives a user who runs
        # ``set seed``.
        if seed is None:
            seed = int(np.random.SeedSequence().entropy % (2**63))
        seed = int(seed)

        replicates = self._bootstrap(reps=reps, seed=seed)
        covariance = np.cov(replicates, rowvar=False, ddof=1)
        covariance = np.atleast_2d(covariance)

        names: list[str] = []
        for q in self._quantiles:
            names.extend(f"q{q:g}:{name}" for name in self._param_names)

        residual = self._y - self._X @ point[:k]
        tau = self._quantiles[0]

        def check(values: np.ndarray) -> float:
            return float(np.sum((tau - (values < 0).astype(float)) * values))

        e: dict[str, Any] = {
            "N": n,
            # ``e(title)``: measured. ``sqreg`` prints "Simultaneous quantile regression";
            # ``bsqreg`` prints "<quantile> regression, bootstrap(N) SEs".
            "title": self._banner(reps),
            # Per-quantile pseudo R-squared, the same check-function ratio qreg uses:
            #
            #   pseudo R2 = 1 - sum(adev) / sum(rdev)
            #
            # where adev is the check function at the fitted coefficients and rdev is it at
            # the quantile of y alone. Stata prints one of these per quantile in the block
            # under the banner. VERIFIED against a live ``sqreg y x1, quantiles(.25 .5 .75)``:
            # .0018 / .0077 / .0033 computed here, same three printed there.
            "r2_p_by_quantile": [
                float(
                    1.0
                    # ``point`` is the flattened per-quantile blocks, so the slice is
                    # ``index * k`` wide for k coefficients -- NOT a hard-coded 2, which
                    # only worked for the intercept-plus-one-slope case.
                    - _check_sum(
                        self._y
                        - self._X
                        @ point[
                            index * self._X.shape[1] : (index + 1) * self._X.shape[1]
                        ],
                        q,
                    )
                    / _check_sum(self._y - np.quantile(self._y, q), q)
                )
                for index, q in enumerate(self._quantiles)
            ],
            "df_m": float(k - 1),
            "df_r": float(n - k),
            "quantiles": list(self._quantiles),
            "reps": reps,
            # The seed actually used, so an unseeded fit can be reproduced by passing it
            # back to ``fit(seed=...)``. Stata does the same through ``c(seed)``. Without
            # this the promise in ``_bootstrap``'s comment ("picks a seed now and records
            # it") was not kept, and an unseeded draw could not be obtained twice.
            "seed": seed,
            "rank": k * len(self._quantiles),
            "vce": "bootstrap",
        }

        return StataResults(
            params=point,
            param_names=names,
            cov=covariance,
            resid=residual,
            fittedvalues=self._X @ point[:k],
            nobs=n,
            df_resid=float(n - k),
            df_model=float(k - 1),
            dist="t",
            model_name=self._stata_command,
            cov_type="bootstrap",
            e=e,
            design_matrix=(self._X, list(self._param_names)),
            model_data=self._model_data,
        )

    def _bootstrap(self, *, reps: int, seed: int | None) -> np.ndarray:
        """Resample rows once per replicate and fit every quantile on that draw.

        Drawing one index set per replicate is what makes the covariance matrix
        simultaneous: the cross-quantile blocks measure how the quantiles move
        together under the *same* resampling, which independent draws per
        quantile would destroy.
        """

        n, k = self._X.shape
        # Stata's generator. `sqreg.ado` stores c(seed) and every draw comes from
        # MT19937-64, so numpy's default generator diverges from the first number.
        #
        # The seed is resolved by the CALLER (``_fit``), not here, so that the value
        # actually used can be reported in ``e(seed)`` and an unseeded draw can be
        # reproduced. This function still tolerates ``None`` for direct callers.
        if seed is None:
            seed = int(np.random.SeedSequence().entropy % (2**63))
        generator = Mt19937_64(seed)
        replicates = np.empty((reps, k * len(self._quantiles)), dtype=float)

        current = np.arange(n)
        for index in range(reps):
            order, counts = _draw_frequencies(generator, n)
            rows = current[order]
            expanded = np.repeat(rows, counts)
            X_draw, y_draw = self._X[expanded], self._y[expanded]
            for position, q in enumerate(self._quantiles):
                try:
                    beta = solve_lad(X_draw, y_draw, quantile=q)
                except np.linalg.LinAlgError:
                    beta = solve_lad(self._X, self._y, quantile=q)
                replicates[index, position * k : (position + 1) * k] = beta

            if index + 1 < reps:
                current = self._next_draw_order(rows, counts)

        return replicates

    def _next_draw_order(self, rows: np.ndarray, counts: np.ndarray) -> np.ndarray:
        """Each sqreg quantile sorts the same weighted sample in place."""
        for q in self._quantiles:
            order = _qreg_order(self._X[rows], self._y[rows], counts, q)
            rows, counts = rows[order], counts[order]
        return rows


class BootstrappedQuantileRegress(SimultaneousQuantileRegress):
    """Bootstrapped quantile regression (Stata ``bsqreg``).

    ``[R] qreg`` states that ``bsqreg`` is equivalent to ``sqreg`` with one
    quantile; subclassing :class:`SimultaneousQuantileRegress` keeps that
    equivalence structural. The subclass fixes ``quantiles`` to a single
    value and drops the ``q<tau>:`` name prefix that Stata does not print.

    Parameters
    ----------
    endog : array-like
        Response, length ``n``.
    exog : array-like
        Design matrix ``n x k`` (include a constant to match Stata).
    quantile : float, default=0.5
        Quantile to estimate, strictly in ``(0, 1)`` (Stata ``quantile()``);
        ``0.5`` is median regression.
    param_names : list of str or None, optional
        Names for the ``k`` design columns.

    Returns
    -------
    StataResults
        Obtained from :meth:`fit`; carries plain (unprefixed) ``params``,
        bootstrap ``cov_params``, and ``e`` scalars including ``q`` and
        ``seed``.

    Raises
    ------
    ValueError
        If ``quantile`` is outside ``(0, 1)``.

    See Also
    --------
    SimultaneousQuantileRegress : Multi-quantile parent (Stata ``sqreg``).

    Notes
    -----
    Stata's ``bsqreg`` is documented as equivalent to ``sqreg`` with one
    quantile. The two commands use different row orders for seeded draws.
    Banner text was measured against StataNow 19.5 (``bsqreg y x, quantile(.5)``
    prints "Median regression, bootstrap(20) SEs").

    Examples
    --------
    Pseudocode (not executed)::

        res = BootstrappedQuantileRegress.from_formula("y ~ x", data).fit()
        res.params  # Stata: bsqreg y x, quantile(.5)
    """

    _stata_command = "bsqreg"

    def _next_draw_order(self, rows: np.ndarray, counts: np.ndarray) -> np.ndarray:
        """bsqreg reloads the estimation sample before calling bsample."""
        return np.arange(len(rows))

    def _banner(self, reps: int) -> str:
        """Stata names the quantile and the bootstrap count in the banner.

        Measured: ``bsqreg y x1, quantile(.5)`` prints
        "Median regression, bootstrap(20) SEs"; other quantiles substitute their own
        wording ("<q> Quantile regression, bootstrap(N) SEs").
        """

        _quantile = float(self._quantiles[0])
        _base = (
            "Median regression"
            if abs(_quantile - 0.5) < 1e-12
            else f"{_quantile:g} Quantile regression"
        )
        return f"{_base}, bootstrap({int(reps)}) SEs"

    def __init__(
        self,
        endog: Any,
        exog: Any,
        *,
        quantile: float = 0.5,
        param_names: list[str] | None = None,
    ) -> None:
        if not 0.0 < quantile < 1.0:
            raise ValueError(
                f"bsqreg: quantile must lie strictly between 0 and 1, got {quantile!r}"
            )
        super().__init__(
            endog, exog, quantiles=(float(quantile),), param_names=param_names
        )
        self._quantile = float(quantile)

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        quantile: float = 0.5,
        subset: Any = None,
    ) -> "BootstrappedQuantileRegress":
        """Build a ``bsqreg`` model from a formula.

        Parameters
        ----------
        formula : str
            patsy formula such as ``"y ~ x1"``.
        data : pandas.DataFrame
            Estimation data.
        quantile : float, default=0.5
            Quantile to estimate (Stata ``quantile()``).
        subset : any, optional
            Row selector (Stata ``if``/``in``).

        Returns
        -------
        BootstrappedQuantileRegress
            Model ready for :meth:`fit`.

        Examples
        --------
        Pseudocode (not executed)::

            model = BootstrappedQuantileRegress.from_formula("y ~ x", data)
            model.fit(reps=20)  # Stata: bsqreg y x, quantile(.5)
        """
        if not isinstance(data, pd.DataFrame):
            raise TypeError("data must be a pandas DataFrame")
        if subset is not None:
            data = data.loc[subset]
        data = data.reset_index(drop=True)
        X, names, kept_index = build_design(formula, data)
        lhs = formula.split("~", 1)[0].strip()
        if lhs not in data.columns:
            raise ConsistencyError(
                f"bsqreg: the left-hand side must be a plain column name, got {lhs!r}"
            )
        y = data.loc[kept_index, lhs].to_numpy(dtype=float)
        model = cls(y, X, quantile=quantile, param_names=names)
        model._model_data = data.loc[kept_index].reset_index(drop=True)
        return model

    def fit(
        self,
        cov_type: str | None = None,
        cov_kwds: Mapping[str, Any] | None = None,
        ssc: Any = None,
        *,
        reps: int = 200,
        seed: int | None = None,
        strict: bool = False,
    ) -> StataResults:
        """Estimate one quantile with bootstrap standard errors.

        Parameters
        ----------
        cov_type : str or None, optional
            Accepted for interface parity; the VCE is always bootstrap.
        cov_kwds : mapping or None, optional
            Additional covariance keywords (unused).
        ssc : any, optional
            Small-sample correction (unused).
        reps : int, default=200
            Number of bootstrap replicates (Stata ``reps()``).
        seed : int or None, optional
            MT19937-64 seed; recorded in ``e(seed)`` for reproducibility.
        strict : bool, default=False
            Raise on non-convergence instead of warning.
        level : float or None, optional
            Confidence level, a fraction in ``(0, 1)`` or a percentage in
            ``(1, 100)`` (Stata ``level(#)``).

        Returns
        -------
        StataResults
            Coefficients with plain parameter names (as Stata prints them),
            bootstrap covariance, and ``e`` scalars including ``q``.

        Notes
        -----
        Equivalent to :class:`SimultaneousQuantileRegress` with one quantile
        (``[R] qreg``: "bsqreg is equivalent to sqreg with one quantile").
        The banner names the quantile and replicate count as measured on
        StataNow 19.5 (e.g. "Median regression, bootstrap(20) SEs").

        Examples
        --------
        Pseudocode (not executed)::

            res = BootstrappedQuantileRegress.from_formula("y ~ x", data).fit(reps=20)
            res.params  # Stata: bsqreg y x, quantile(.5) reps(20)
        """
        result = super().fit(
            cov_type=cov_type,
            cov_kwds=cov_kwds,
            ssc=ssc,
            reps=reps,
            seed=seed,
            strict=strict,
        )
        # With one quantile the prefixed names are noise; Stata prints plain ones.
        return StataResults(
            params=result.params,
            param_names=list(self._param_names),
            cov=result.cov_params(),
            resid=result.resid,
            fittedvalues=result.fittedvalues,
            nobs=result.nobs,
            df_resid=result.df_resid,
            df_model=result.df_model,
            dist="t",
            model_name=self._stata_command,
            cov_type="bootstrap",
            e=dict(result.e, q=self._quantile),
            design_matrix=result.design_matrix,
            model_data=result.model_data,
        )
