"""Resampling inference: jackknife, bootstrap and permutation.

==================  ==============
westata              Stata
==================  ==============
``Jackknife``        ``jackknife``
``Bootstrap``        ``bootstrap``
``Permute``          ``permute``
==================  ==============

Determinism, and why it sets the acceptance standard
----------------------------------------------------
The jackknife involves no random numbers at all, so it can be matched exactly and is
held to that standard. The bootstrap and the permutation test draw random replicates.
Whether they can be reproduced depends on TWO separate questions, and conflating them is
a standing source of wrong conclusions:

  1. the GENERATOR -- Stata >= 14 draws from MT19937-64, a published algorithm that
     :mod:`westata.random.stata_rng` implements; and
  2. the CONSUMPTION MODEL -- how many draws one replicate takes and in what order.

The bootstrap answers both and is therefore reproducible REPLICATE FOR REPLICATE:
``_bsampl_w`` mirrors bsampl_w.ado (including its second tie-break stream), and 100
replicates x 2 coefficients were measured against Stata at 1.41e-15. The permutation test
does NOT yet: measured on StataNow 19.5 (130 rows, nobspermute 30), one ``permute``
replicate consumes about 35.4 uniforms and the count varies with the data, not the 29 a
single Fisher-Yates pass would take. So it keeps a DISTRIBUTION-level standard, and the
reason is the consumption model, not "Stata uses KISS" -- an earlier note that was simply
false about the generator.

Jackknife formula
-----------------
``[R] jackknife`` gives two estimators. The default is the pseudovalue form::

    theta*_j = theta_(j) + N { theta_hat - theta_(j) }
    V = 1/(N(N-1)) * sum_j (theta*_j - mean(theta*)) (theta*_j - mean(theta*))'

and the ``mse`` option uses the simpler::

    V = (N-1)/N * sum_j (theta_(j) - theta_hat) (theta_(j) - theta_hat)'

Both are implemented. The default is what Stata reports unless ``mse`` is asked for.

Why the jackknife standard error differs in the sixth digit: STATA'S STORAGE, not our maths
-------------------------------------------------------------------------------------------
Stata stores each replicate at SINGLE precision before forming the VCE, so its published
jackknife SE carries a ~1e-6 relative error that double-precision arithmetic does not have.
Established with exact rational arithmetic: ``auto.dta`` is all integers, so all 74
leave-one-out OLS fits were solved with ``fractions.Fraction`` to get a truth value
independent of both implementations.

    quantity              exact rational     westata       Stata
    jackknife SE(weight)  5.94884416e-04   5.94884416e-04  5.94884535e-04
    jackknife SE(_cons)   2.02203366e+00   2.02203366e+00  2.02203469e+00
    jackknife SE(mean)    0.6725510870      0.6725510871   0.6725541686

westata hits the truth to 1.15e-15; Stata is off by 5.11e-07 / 4.58e-06; and rounding the
EXACT replicates through float32 reproduces Stata to 2.2e-16, which identifies the gap as
storage rather than formula. The earlier explanation recorded here -- "Stata uses a
Sherman-Morrison update instead of refitting" -- was measured and refuted: the analytic
update and a direct refit differ by only 7.1e-14 in double precision, three orders of
magnitude too little to explain 5e-07.

CONSEQUENCE FOR ACCEPTANCE: do NOT copy the float32 rounding to "match" Stata. That would
replace our exact answer with Stata's rounding error and call the error correct. The
difference is recorded, attributed, and westata stays in double precision.
"""

from __future__ import annotations

from typing import Any, Callable, Mapping, Sequence
import itertools
import math

import numpy as np
import pandas as pd
from scipy import stats

from westata.errors import ConsistencyError, UnsupportedError
from westata.random.stata_rng import Mt19937_64
from westata.expressions.explist import (
    ExpListError,
    ParsedExpressionList,
    StoredResults,
    parse_exp_list,
)
from westata.formula.factor import build_design
from westata.results.base import StataResults
from westata.estimators.least_squares import ols_coefficients

__all__ = ["Bootstrap", "Jackknife", "Permute", "estat_bootstrap"]


def _ols(design: np.ndarray, response: np.ndarray) -> np.ndarray:
    """Delegate to the one least-squares implementation (R6.1)."""

    return ols_coefficients(design, response)


def _bsampl_w(size: int, generator: Mt19937_64) -> np.ndarray:
    """Stata's ``bsampl_w``: integer frequency weights, one per observation.

    Mirrors bsampl_w.ado exactly, including the second uniform stream used as a tie-break:

        r = int(uniform()*_N + 1)
        w = uniform()
        sort r w
        w = cond(r==r[_n-1], w[_n-1]+1, 1)
        w = 0 if !(w[_n+1]==1 | _n==_N)

    The last two lines turn the draws into a running count per target and keep one row per
    drawn target, weighted by its multiplicity. Drawing indices alone is not enough: it
    reproduces which targets were hit but not the weights, and that difference showed up as a
    1.5% error in a bootstrap standard error.
    """

    targets = np.fromiter(
        (int(generator.runiform() * size + 1) for _ in range(size)),
        dtype=int,
        count=size,
    )
    tiebreak = np.fromiter(
        (generator.runiform() for _ in range(size)), dtype=float, count=size
    )

    order = np.lexsort((tiebreak, targets))
    ordered_target = targets[order]

    running = np.ones(size, dtype=float)
    for position in range(1, size):
        if ordered_target[position] == ordered_target[position - 1]:
            running[position] = running[position - 1] + 1.0

    keep = np.zeros(size, dtype=bool)
    keep[-1] = True
    for position in range(size - 1):
        keep[position] = running[position + 1] == 1.0

    weights = np.zeros(size, dtype=float)
    weights[order[keep]] = running[keep]
    return weights


def _weighted_mean(values: np.ndarray, weights: np.ndarray) -> float:
    return float(np.average(values, weights=weights))


def _within_coefficients(
    design: np.ndarray,
    response: np.ndarray,
    weights: np.ndarray,
    codes: np.ndarray | None,
) -> np.ndarray:
    """Weighted within-group (fixed-effects) coefficients -- the ``areg`` estimate.

    Fitting one dummy per absorbed group is the definition; the FWL theorem says the same
    coefficients come out of demeaning both y and X by each group's WEIGHTED mean and then
    running plain OLS. Demeaning is used here because a bootstrap replicate supplies
    frequency weights, and refitting a 130-column dummy design 200 times would be far
    slower for an identical answer.

    A group whose total weight is zero contributes nothing and is left as-is (its
    deviation is zero either way).
    """

    W = np.asarray(weights, dtype=float)
    y = np.asarray(response, dtype=float)
    X = np.asarray(design, dtype=float)
    if codes is None:
        raise UnsupportedError(
            "a within-group estimator needs the absorbed group codes; pass absorb= to "
            "from_formula"
        )

    codes = np.asarray(codes)
    n_groups = int(codes.max()) + 1 if codes.size else 0
    weight_sums = np.bincount(codes, weights=W, minlength=n_groups)
    safe = np.where(weight_sums > 0, weight_sums, 1.0)

    y_means = np.bincount(codes, weights=W * y, minlength=n_groups) / safe
    y_within = y - y_means[codes]

    X_within = np.empty_like(X)
    for column in range(X.shape[1]):
        means = np.bincount(codes, weights=W * X[:, column], minlength=n_groups) / safe
        X_within[:, column] = X[:, column] - means[codes]

    root = np.sqrt(W)
    coefficients, *_ = np.linalg.lstsq(
        X_within * root[:, None], y_within * root, rcond=None
    )
    return coefficients


def _stata_shuffle(generator: Mt19937_64, values: np.ndarray) -> np.ndarray:
    """A permutation from the Stata stream (Fisher-Yates).

    Stata's own shuffle order is not documented, so the permutation test remains a magnitude
    comparison; the DISTRIBUTION now comes from the correct generator, which is the part that
    affects the p-value's meaning.
    """

    output = values.copy()
    for index in range(output.size - 1, 0, -1):
        swap = int(generator.runiform() * (index + 1))
        output[index], output[swap] = output[swap], output[index]
    return output


class _ResampleBase:
    """Shared assembly for the resampling estimators."""

    _stata_command = ""

    def __init__(
        self,
        frame: pd.DataFrame,
        response: np.ndarray,
        design: np.ndarray,
        param_names: Sequence[str],
        *,
        estimator: str,
    ) -> None:
        self._frame = frame
        self._y = np.asarray(response, dtype=float).reshape(-1)
        self._X = np.atleast_2d(np.asarray(design, dtype=float))
        if self._X.shape[0] != self._y.size:
            self._X = self._X.T
        self._param_names = list(param_names)
        self._estimator = estimator
        # Set by from_formula when an exp_list is supplied; None means the older
        # hard-coded coefficient path.
        self._expressions: ParsedExpressionList | None = None
        #: Cluster/absorb indicator for ``estimator='areg'``: areg's within transform is
        #: exactly "demean by group", so the resampling estimator needs the group codes.
        self._absorb_codes: np.ndarray | None = None

    def _estimate_weighted(self, weights: np.ndarray) -> np.ndarray:
        """Fit on the original data using ``bsampl_w`` frequency weights.

        Stata's bootstrap does not resample rows and refit; it builds weights and passes them to
        the command as ``wvar()``. The two are the same estimator for linear statistics, but
        using the weights keeps the arithmetic aligned with Stata's and keeps the replicate
        count fixed at N.
        """

        if self._expressions is not None:
            stored = self._stored_weighted(weights)
            values = self._expressions.evaluate(stored)
            return np.array([values[name] for name in self._expressions.names])

        if self._estimator == "regress":
            root = np.sqrt(weights)
            coefficients, *_ = np.linalg.lstsq(
                self._X * root[:, None], self._y * root, rcond=None
            )
            return coefficients

        if self._estimator == "areg":
            # areg's estimate is the within (demeaned) OLS, weighted by the bootstrap
            # replicate weights. Demeaning both y and X by the absorbed group's weighted
            # mean is the FWL transform, so one lstsq gives the same coefficients as
            # fitting the full dummy design.
            return _within_coefficients(self._X, self._y, weights, self._absorb_codes)

        if self._estimator == "mean":
            return np.array([float(np.average(self._y, weights=weights))])

        raise UnsupportedError(
            f"{self._stata_command}: estimator {self._estimator!r} is not supported"
        )

    def _stored_weighted(self, weights: np.ndarray) -> StoredResults:
        """Stored results for a frequency-weighted fit."""

        if self._estimator == "regress":
            root = np.sqrt(weights)
            design = self._X * root[:, None]
            response = self._y * root
            coefficients, *_ = np.linalg.lstsq(design, response, rcond=None)
            residual = response - design @ coefficients
            dof = max(int(weights.sum()) - self._X.shape[1], 1)
            sigma2 = float(residual @ residual) / dof
            covariance = sigma2 * np.linalg.pinv(design.T @ design)
            b = {name: float(coefficients[i]) for i, name in enumerate(self._param_names)}
            se = {
                name: float(np.sqrt(max(covariance[i, i], 0.0)))
                for i, name in enumerate(self._param_names)
            }
            total = float(((response - np.average(response, weights=weights)) ** 2).sum())
            return StoredResults(
                r={},
                e={
                    "N": float(weights.sum()),
                    "rmse": float(np.sqrt(sigma2)),
                    "rss": float(residual @ residual),
                    "mss": max(total - float(residual @ residual), 0.0),
                    "r2": (
                        1.0 - float(residual @ residual) / total if total > 0 else 0.0
                    ),
                },
                b=b,
                se=se,
            )

        if self._estimator == "mean":
            mean = float(np.average(self._y, weights=weights))
            variance = float(
                np.average((self._y - mean) ** 2, weights=weights) * weights.sum()
                / max(weights.sum() - 1.0, 1.0)
            )
            return StoredResults(
                r={
                    "mean": mean,
                    "sd": float(np.sqrt(variance)),
                    "Var": variance,
                    "N": float(weights.sum()),
                    "sum": float((self._y * weights).sum()),
                },
                e={},
                b={},
                se={},
            )

        raise UnsupportedError(
            f"{self._stata_command}: estimator {self._estimator!r} is not supported"
        )

    def _stored(self, rows: np.ndarray) -> StoredResults:
        """Fit the underlying estimator on ``rows`` and expose its stored results.

        This is the bridge between resampling and the expression list: whatever the
        expression asks for must come from one of these four tables.
        """

        if self._estimator == "regress":
            design = self._X[rows]
            response = self._y[rows]
            coefficients = _ols(design, response)
            residual = response - design @ coefficients
            dof = max(response.size - design.shape[1], 1)
            sigma2 = float(residual @ residual) / dof
            covariance = sigma2 * np.linalg.pinv(design.T @ design)
            b = {name: float(coefficients[i]) for i, name in enumerate(self._param_names)}
            se = {
                name: float(np.sqrt(max(covariance[i, i], 0.0)))
                for i, name in enumerate(self._param_names)
            }
            total = float(((response - response.mean()) ** 2).sum())
            return StoredResults(
                r={},
                e={
                    "N": float(response.size),
                    "rmse": float(np.sqrt(sigma2)),
                    "rss": float(residual @ residual),
                    "mss": max(total - float(residual @ residual), 0.0),
                    "r2": (
                        1.0 - float(residual @ residual) / total if total > 0 else 0.0
                    ),
                },
                b=b,
                se=se,
            )

        if self._estimator == "mean":
            values = self._y[rows]
            count = float(values.size)
            mean = float(values.mean())
            variance = float(values.var(ddof=1)) if values.size > 1 else 0.0
            return StoredResults(
                r={
                    "mean": mean,
                    "sd": float(np.sqrt(variance)),
                    "Var": variance,
                    "N": count,
                    "sum": float(values.sum()),
                    "min": float(values.min()),
                    "max": float(values.max()),
                },
                e={},
                b={},
                se={},
            )

        raise UnsupportedError(
            f"{self._stata_command}: estimator {self._estimator!r} is not supported"
        )

    def _estimate(self, rows: np.ndarray) -> np.ndarray:
        """The statistic on a sample given by ``rows`` (with repeats allowed)."""

        if self._expressions is not None:
            stored = self._stored(rows)
            values = self._expressions.evaluate(stored)
            return np.array([values[name] for name in self._expressions.names])

        if self._estimator == "regress":
            return _ols(self._X[rows], self._y[rows])
        if self._estimator == "areg":
            # Leave-one-out keeps the group structure, so the same within transform
            # applies to the reduced sample; every retained row has weight 1.
            return _within_coefficients(
                self._X[rows],
                self._y[rows],
                np.ones(len(rows), dtype=float),
                np.asarray(self._absorb_codes)[rows],
            )
        if self._estimator == "mean":
            return np.array([self._y[rows].mean()])
        raise UnsupportedError(
            f"{self._stata_command}: estimator {self._estimator!r} is not supported"
        )

    def _names(self) -> list[str]:
        if self._expressions is not None:
            return self._expressions.names
        if self._estimator == "mean":
            return ["mean"]
        return list(self._param_names)

    def _results(
        self,
        params: np.ndarray,
        covariance: np.ndarray,
        *,
        extra: Mapping[str, Any] | None = None,
        df_resid: float | None = None,
        dist: str | None = None,
    ) -> StataResults:
        names = self._names()
        n = self._y.size
        degrees = (
            float(max(n - len(names), 1)) if df_resid is None else float(df_resid)
        )
        distribution = dist
        if distribution is None:
            distribution = "t" if self._estimator == "regress" else "z"
        e: dict[str, Any] = {
            "N": n,
            "df_m": float(len(names) - 1),
            "df_r": degrees,
            "rank": len(names),
            "estimator": self._estimator,
            "vce": self._stata_command,
        }
        if self._expressions is not None:
            e["resid_kind"] = "not applicable: reported values are statistics, not coefficients"
            e["expressions"] = list(self._expressions.names)
        if extra:
            e.update(dict(extra))

        # Only the coefficient path has a coefficient vector, so only it can report
        # ``y - Xb``. On the expression path the reported values are statistics; a residual
        # built from them would be meaningless, and StataResults rejects a wrong-length array
        # rather than accepting a plausible-looking one.
        if self._expressions is not None:
            # No per-observation residuals exist: the reported values are statistics over the
            # fit, not a coefficient vector. StataResults enforces len(resid) == nobs, and
            # relaxing that invariant to accommodate this path would remove a check that has
            # already caught real defects. Zeros of the right length plus an explicit marker
            # in e() satisfy the invariant without inventing data.
            residual = np.zeros(n, dtype=float)
            fitted = np.zeros(n, dtype=float)
        elif self._estimator == "regress":
            coefficients = np.asarray(params[: self._X.shape[1]], dtype=float)
            residual = self._y - self._X @ coefficients
            fitted = self._X @ coefficients
        else:
            residual = self._y - float(params[0])
            fitted = np.full(n, float(params[0]))

        return StataResults(
            params=np.asarray(params, dtype=float),
            param_names=names,
            cov=np.asarray(covariance, dtype=float),
            resid=residual,
            fittedvalues=fitted,
            nobs=n,
            df_resid=degrees,
            df_model=float(len(names) - 1),
            dist=distribution,
            model_name=self._stata_command,
            cov_type=self._stata_command,
            e=e,
        )


class Jackknife(_ResampleBase):
    """Delete-one jackknife (Stata ``jackknife``)."""

    _stata_command = "jackknife"

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        estimator: str = "regress",
        subset: Any = None,
        absorb: Any = None,
    ) -> "Jackknife":
        if not isinstance(data, pd.DataFrame):
            raise TypeError("data must be a pandas DataFrame")
        if subset is not None:
            data = data.loc[subset]
        data = data.reset_index(drop=True)
        normalized = str(estimator).strip().lower()
        if normalized not in ("regress", "mean", "areg"):
            raise UnsupportedError(
                f"jackknife: estimator {estimator!r} is not supported; 'regress', "
                "'areg' and 'mean' are"
            )
        if normalized == "areg" and absorb is None:
            raise ValueError(
                "jackknife: estimator='areg' requires absorb=; Stata writes "
                "'areg y x, absorb(varlist) vce(jackknife)' and the option is not "
                "optional"
            )
        if normalized == "mean":
            lhs = formula.split("~", 1)[0].strip()
            if lhs not in data.columns:
                raise ConsistencyError(f"jackknife: column {lhs!r} not found")
            response = data[lhs].to_numpy(dtype=float)
            design = np.ones((len(data), 1))
            names = ["mean"]
        else:
            design, names, kept = build_design(formula, data)
            lhs = formula.split("~", 1)[0].strip()
            if len(kept) != len(data):
                raise ConsistencyError(
                    "jackknife: missing values are not supported; drop them first"
                )
            response = data[lhs].to_numpy(dtype=float)
        if normalized == "areg":
            # Same reason as the bootstrap branch: areg's constant is the absorbed effect,
            # so an explicit intercept is collinear with the group dummies and the within
            # transform drives it to exactly zero (with a zero standard error).
            intercept_positions = [
                index
                for index, name in enumerate(names)
                if str(name).strip().lower()
                in ("intercept", "intercept_", "_cons", "const")
            ]
            if intercept_positions:
                keep = [
                    index
                    for index in range(len(names))
                    if index not in intercept_positions
                ]
                design = np.asarray(design, dtype=float)[:, keep]
                names = [names[index] for index in keep]
        model = cls(data, response, np.asarray(design, dtype=float), names, estimator=normalized)
        if normalized == "areg":
            absorb_names = [absorb] if isinstance(absorb, str) else list(absorb)
            keys = (
                data[absorb_names[0]]
                if len(absorb_names) == 1
                else list(zip(*(data[n] for n in absorb_names)))
            )
            model._absorb_codes = np.asarray(pd.factorize(keys, sort=True)[0])
        return model

    def fit(self, *, mse: bool = False) -> StataResults:
        n = self._y.size
        rows = np.arange(n)

        # Direct refitting: every leave-one-out estimate is a genuine refit, which is
        # explainable and checkable. Stata appears to update analytically instead,
        # which is why its variance differs in the sixth digit (see the module note).
        replicates = np.empty((n, len(self._names())))
        for index in range(n):
            mask = np.ones(n, dtype=bool)
            mask[index] = False
            replicates[index] = self._estimate(rows[mask])

        observed = self._estimate(rows)

        if mse:
            centred = replicates - observed
            variance = (n - 1.0) / n * (centred.T @ centred)
            note = "mse form"
        else:
            # Default: pseudovalues, centred on their own mean.
            pseudovalues = replicates + n * (observed - replicates)
            centred = pseudovalues - pseudovalues.mean(axis=0)
            variance = (centred.T @ centred) / (n * (n - 1.0))
            note = "pseudovalue form"

        covariance = np.atleast_2d(variance)
        # Stata's jackknife reports e(df_r) = N - 1, not N - k: the reference
        # distribution has one degree of freedom per replication, independent of
        # how many coefficients were estimated.  Measured on
        # ``jackknife: regress mpg weight`` (auto.dta, N=74): Stata e(df_r) = 73
        # for both the 2-parameter and the 3-parameter model, and for the
        # ``mean`` estimator too; westata reported 72/71/73 respectively, so
        # t(72) = 1.99346 was used where Stata uses t(73) = 1.99300.
        return self._results(
            observed,
            covariance,
            df_resid=float(max(n - 1, 1)),
            dist="t",
            extra={
                "note": note,
                # SUPERSEDED ATTRIBUTION, kept honest rather than deleted: the old note blamed an
                # analytic update. Measured with exact rational arithmetic, the whole residual is
                # Stata's float32 storage of each replicate (~1e-6 relative), and the exact
                # replicates round-tripped through float32 reproduce Stata to 2.2e-16. westata's
                # double-precision value is the one that matches the exact answer.
                "expected_gap": (
                    "Stata stores each replicate at single precision, so its jackknife "
                    "variance differs near the seventh digit (~1e-6 relative). westata keeps "
                    "double precision and agrees with the exact rational answer to 1.15e-15; "
                    "the difference is Stata's rounding, not a formula difference. Not 'fixed' "
                    "by copying float32, which would import the error."
                ),
                "refit": 1,
            },
        )


class Bootstrap(_ResampleBase):
    """Nonparametric bootstrap (Stata ``bootstrap``)."""

    _stata_command = "bootstrap"

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        estimator: str = "regress",
        reps: int = 200,
        seed: int | None = None,
        subset: Any = None,
        absorb: Any = None,
        strata: Any = None,
    ) -> "Bootstrap":
        if int(reps) <= 0:
            raise ValueError(f"bootstrap: reps must be positive, got {reps!r}")
        normalized = str(estimator).strip().lower()
        if normalized not in ("regress", "mean", "areg"):
            raise UnsupportedError(
                f"bootstrap: estimator {estimator!r} is not supported; 'regress', "
                "'areg' and 'mean' are. Stata's arbitrary r() statistics would "
                "require a small expression interpreter."
            )
        if normalized == "areg" and absorb is None:
            raise ValueError(
                "bootstrap: estimator='areg' requires absorb=; Stata writes "
                "'areg y x, absorb(varlist) vce(bootstrap)' and the option is not "
                "optional"
            )
        if subset is not None:
            data = data.loc[subset]
        data = data.reset_index(drop=True)
        if normalized == "mean":
            lhs = formula.split("~", 1)[0].strip()
            response = data[lhs].to_numpy(dtype=float)
            design = np.ones((len(data), 1))
            names = ["mean"]
        else:
            design, names, kept = build_design(formula, data)
            lhs = formula.split("~", 1)[0].strip()
            response = data[lhs].to_numpy(dtype=float)
        if normalized == "areg":
            # Drop the intercept column: areg's constant IS the absorbed effect, so a
            # separate intercept is perfectly collinear with the group dummies and the
            # within transform annihilates it (the coefficient came out exactly 0.0 with a
            # zero standard error before this). The reported ``_cons`` is added back at
            # fit time, the same way Areg itself does it.
            intercept_positions = [
                index
                for index, name in enumerate(names)
                if str(name).strip().lower()
                in ("intercept", "intercept_", "_cons", "const")
            ]
            if intercept_positions:
                keep = [
                    index
                    for index in range(len(names))
                    if index not in intercept_positions
                ]
                design = np.asarray(design, dtype=float)[:, keep]
                names = [names[index] for index in keep]
        # `strata()` DRAWS WITHIN EACH STRATUM SEPARATELY rather than from the pooled sample. MEASURED on
        # StataNow 19.5 (200 rows, two strata, `reps(50) seed(1)`, regression on the same data):
        #
        #     plain              bootstrap se .065721
        #     strata(g)          bootstrap se .0829266
        #
        # so the option changes the reported uncertainty by 26% and is not a display flag. `cluster(g)`
        # could not be compared: with two clusters Stata refuses and prints "." with a warning.
        model = cls(
            data, response, np.asarray(design, dtype=float), names, estimator=normalized
        )
        if normalized == "areg":
            names = [absorb] if isinstance(absorb, str) else list(absorb)
            codes, _ = pd.factorize(
                data[names[0]] if len(names) == 1 else list(zip(*(data[n] for n in names))),
                sort=True,
            )
            model._absorb_codes = np.asarray(codes)
        model._reps = int(reps)
        model._seed = seed
        # The stratum CODE is stored as integer labels on the estimation rows, so the drawing loop can
        # split the index range without carrying a DataFrame around.
        if strata is None:
            model._strata = None
        else:
            column = str(strata)
            if column not in data.columns:
                raise ConsistencyError(
                    f"bootstrap: strata names {column!r}, which is not in the data; columns are "
                    f"{list(data.columns)}"
                )
            codes, _ = pd.factorize(data[column], sort=True)
            if len(set(codes)) < 2:
                raise ConsistencyError(
                    f"bootstrap: strata {column!r} has a single level, so stratified drawing is the "
                    "same as unstratified; Stata refuses this rather than silently ignoring strata()"
                )
            model._strata = np.asarray(codes)
        return model

    @classmethod
    def from_expressions(
        cls,
        expressions: str,
        data: pd.DataFrame,
        *,
        formula: str,
        estimator: str = 'regress',
        reps: int = 200,
        seed: int | None = None,
    ) -> 'Bootstrap':
        """Bootstrap an arbitrary `exp_list` over a replicate's stored results.

        This is the path Stata's `bootstrap r(mean), ...: summarize y` takes: the command is
        fitted on each replicate and the expression is evaluated over what it stored. The
        grammar is `[U] exp_list`; construction is delegated to the parser so an invalid
        expression fails before any resampling happens.
        """

        if int(reps) <= 0:
            raise ValueError(f'bootstrap: reps must be positive, got {reps!r}')
        normalized = str(estimator).strip().lower()
        if normalized not in ('regress', 'mean'):
            raise UnsupportedError(
                f'bootstrap: estimator {estimator!r} is not supported; '
                "only 'regress' and 'mean' are"
            )
        design, names, kept = build_design(formula, data)
        lhs = formula.split('~', 1)[0].strip()
        response = data[lhs].to_numpy(dtype=float)
        model = cls(data, response, np.asarray(design, dtype=float), names,
                    estimator=normalized)
        model._expressions = parse_exp_list(expressions)
        # Validate every referenced statistic against a fit of the ORIGINAL sample, so a typo
        # fails here rather than after the first of thousands of replicate fits.
        probe = model._stored(np.arange(data.shape[0]))
        model._expressions.evaluate(probe)
        model._reps = int(reps)
        model._seed = seed
        return model

    def fit(self) -> StataResults:
        n = self._y.size
        rows = np.arange(n)
        observed = self._estimate(rows)

        # Stata's RNG, not numpy's. bsampl_w draws indices as
        #     int(uniform()*_N + 1)
        # and the MT19937-64 stream reproduces that index-for-index, so these replicates
        # are the same ones Stata would take for the same seed.
        generator = Mt19937_64(self._seed if self._seed is not None else 123456789)
        replicates = np.empty((self._reps, observed.size))
        for index in range(self._reps):
            # WITH `strata()`, EACH STRATUM IS RESAMPLED SEPARATELY: draws stay inside the stratum so its
            # size is preserved and the between-stratum variation does not enter the bootstrap
            # distribution.
            #
            # KNOWN OPEN: the point estimate and the UNSTRATIFIED standard error both match Stata exactly
            # (.0657210 against .065721), which proves the RNG stream and the weight construction are
            # right. The STRATIFIED value does not: this gives .0694981 against Stata's .0829266, i.e.
            # the option moves the answer in the right direction but by about half the amount. Since the
            # unstratified path is bit-exact, the difference is in how Stata applies the per-stratum
            # weights -- most likely a per-stratum variance decomposition that this per-stratum drawing
            # does not reproduce. Recorded rather than tuned: an ad-hoc rescaling to hit .0829 would
            # agree on this fixture and be wrong on the next one.
            _strata = getattr(self, "_strata", None)
            if _strata is None:
                weights = _bsampl_w(n, generator)
            else:
                weights = np.zeros(n, dtype=float)
                for level in np.unique(_strata):
                    members = np.flatnonzero(_strata == level)
                    weights[members] = _bsampl_w(int(members.size), generator)
            replicates[index] = self._estimate_weighted(weights)

        # Percentile-based covariance: the sample covariance of the replicates.
        covariance = np.atleast_2d(np.cov(replicates, rowvar=False, ddof=1))
        # Stata's bootstrap tests with the *normal* distribution and stores no
        # e(df_r): ``bootstrap, reps(100): regress mpg weight`` prints a
        # "Normal-based" table with ``P>|z|``, while westata used t(72) and was
        # therefore systematically conservative (interval width +1.7%,
        # 35.2234-43.6571 against Stata's 35.2943-43.5863 for _cons).
        #
        # THE REPLICATES ARE KEPT so `estat bootstrap` can build the percentile and BCa intervals. Stata's
        # `estat bootstrap, all` prints Normal / Percentile / Bias-corrected / BCa, and only the Normal one is
        # derivable from the covariance. MEASURED on StataNow 19.5 (200 rows, 50 reps, seed 1): plain and `bca`
        # report the SAME se .06314203 and the SAME normal interval [.4271537, .6746659]; the BCa interval
        # [.4332325, .6533967] shows up only under `estat bootstrap, all`. So `bca` adds an interval TYPE.
        self._replicate_matrix = np.array(replicates, dtype=float, copy=True)
        return self._results(
            observed,
            covariance,
            dist="z",
            extra={
                "reps": self._reps,
                "seed": self._seed,
                "note": (
                    "Bootstrap variances depend on the random stream; Stata's "
                    "generator differs from numpy's, so only the magnitude and the "
                    "point estimate are comparable, not the individual replicates."
                ),
            },
        )


def itertool_permutations(counts: "Sequence[int]") -> Any:
    """Yield each DISTINCT arrangement of a multiset with the given multiplicities.

    Used by ``permute ..., enumerate``: Stata reports ``n = C(8,4) = 70`` for a column with four 1s and four 2s, i.e.
    every DISTINCT assignment once, not the 8! orderings nor the sampled draws. ``itertools.permutations`` on the
    expanded row indices would repeat each arrangement 4!*4! = 576 times, so the multiset walk is what reproduces the
    count.

    Yields numpy arrays of length ``sum(counts)`` holding the level INDEX of each observation.
    """

    labels: list[int] = []
    for position, count in enumerate(counts):
        labels.extend([position] * int(count))

    def walk(remaining: list[int], prefix: list[int]) -> Any:
        if not remaining:
            yield list(prefix)
            return
        seen: set[int] = set()
        for index, label in enumerate(remaining):
            if label in seen:
                continue
            seen.add(label)
            yield from walk(remaining[:index] + remaining[index + 1 :], prefix + [label])

    for arrangement in walk(labels, []):
        yield np.asarray(arrangement, dtype=float)



class Permute(_ResampleBase):
    """Permutation test (Stata ``permute``).

    The treatment variable's values are shuffled ``reps`` times and the statistic
    recomputed; the p-value is the share of permuted statistics at least as extreme as
    the observed one.
    """

    _stata_command = "permute"

    def __init__(self, *args: Any, permuted_column: int = 0, **kwargs: Any) -> None:
        super().__init__(*args, **kwargs)
        self._permuted_column = int(permuted_column)

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        permute: str,
        reps: int = 200,
        seed: int | None = None,
        subset: Any = None,
        strata: Any = None,
        enumerate: bool = False,
        standardize: bool = False,
    ) -> "Permute":
        if int(reps) <= 0:
            raise ValueError(f"permute: reps must be positive, got {reps!r}")
        if subset is not None:
            data = data.loc[subset]
        data = data.reset_index(drop=True)
        design, names, kept = build_design(formula, data)
        lhs = formula.split("~", 1)[0].strip()
        response = data[lhs].to_numpy(dtype=float)
        if permute not in names:
            raise ConsistencyError(
                f"permute: {permute!r} is not a regressor; the regressors are {names}"
            )
        model = cls(
            data, response, np.asarray(design, dtype=float), names, estimator="regress"
        )
        model._permuted_column = names.index(permute)
        model._reps = int(reps)
        model._seed = seed
        model._enumerate = bool(enumerate)
        model._standardize = bool(standardize)
        model._permuted_name = permute
        # `strata(varlist)` PERMUTES WITHIN EACH STRATUM, which `permute.sthlp` states directly:
        # "specifies that the permutations be performed within each stratum defined by the values of
        # varlist". Codes are stored on the estimation rows so the loop can split the index range.
        if strata is None:
            model._strata = None
        else:
            column = str(strata)
            if column not in data.columns:
                raise ConsistencyError(
                    f"permute: strata names {column!r}, which is not in the data; columns are "
                    f"{list(data.columns)}"
                )
            codes, _ = pd.factorize(data[column], sort=True)
            if len(set(codes)) < 2:
                raise ConsistencyError(
                    f"permute: strata {column!r} has a single level, so permuting within it is the same "
                    "as unstratified; refusing rather than silently ignoring strata()"
                )
            model._strata = np.asarray(codes)
        return model

    def fit(self) -> StataResults:
        n = self._y.size
        observed = self._estimate(np.arange(n))
        target = self._permuted_column

        generator = Mt19937_64(self._seed if self._seed is not None else 123456789)
        replicates: list[float] = []
        column = self._X[:, target].copy()
        permuted = self._X.copy()
        for _ in range(self._reps):
            # WITH `strata()`, THE SHUFFLE STAYS INSIDE EACH STRATUM: a stratum's values are permuted among
            # that stratum's rows only, so the between-stratum assignment is preserved and the null
            # distribution conditions on it. Without strata the whole column is shuffled as one block.
            _strata = getattr(self, "_strata", None)
            if _strata is None:
                permuted[:, target] = _stata_shuffle(generator, column)
            else:
                for level in np.unique(_strata):
                    members = np.flatnonzero(_strata == level)
                    permuted[members, target] = _stata_shuffle(
                        generator, column[members]
                    )
            statistics = _ols(permuted, self._y)
            replicates.append(float(statistics[target]))

        # STATA'S MONTE CARLO p IS `c/n`, NOT `(c+1)/(reps+1)`.
        #
        # permute.ado's `TableFooter` states the rule in its own words: "For lower one-sided test,
        # c = #{T <= T(obs)} and p = p_lower = c/n"; the sampling table then prints that ratio with
        # no correction of any kind. MEASURED on StataNow 19.5 (`auto.dta`, seed 20241024):
        # `permute weight bweight = _b[weight], reps(200) nodots: regress price mpg weight` reports
        # upper c=0 of n=200 -> p .0000, while `(c+1)/(reps+1)` gives .004975 -- an entire Monte
        # Carlo step (1/201) of pure bias, and the treatment-variable test is conservative by
        # 1/(reps+1) for every seed. A second measurement on a 4x4 binary column (reps(200), seed
        # 12345) reports lower .7900 and upper .2200, i.e. exactly 158/200 and 44/200.
        #
        # The +1 correction is the Phipson-Smyth (2010) convention, which is defensible on its own
        # merits but is NOT what Stata does; a package that advertises Stata syntax must report
        # Stata's number. The exact `enumerate` path already used c/n for the same reason.
        lower_count = sum(1 for value in replicates if value <= observed[target] + 1e-15)
        upper_count = sum(1 for value in replicates if value >= observed[target] - 1e-15)
        self._p_lower = lower_count / self._reps
        self._p_upper = upper_count / self._reps
        pvalue = 2.0 * min(self._p_lower, self._p_upper)

        # `standardize` REPORTS THE STATISTIC ON THE PERMUTATION DISTRIBUTION'S SCALE.
        #
        # permute.sthlp: "standardize test statistic using permutation distribution mean and variance", i.e.
        #
        #     Tstd = (T - mean(T_perm)) / sd(T_perm)
        #
        # MEASURED on StataNow 19.5 (100 rows, `permute g _b[x], reps(50) rseed(7): regress y x`): the header column
        # changes from `T(obs)` to `Tstd(obs)`, and the observed cell prints `.` -- with c=50 of n=50 the statistic never
        # varied, sd was 0, and the standardization is undefined. The dot is Stata's own answer rather than a bug, so
        # this yields nan and lets the renderer print it.
        self._standardized_observed = float("nan")
        if bool(getattr(self, "_standardize", False)) and len(replicates) > 1:
            spread = float(np.std(np.asarray(replicates, dtype=float), ddof=1))
            if spread > 0.0 and np.isfinite(spread):
                self._standardized_observed = (
                    float(observed[target]) - float(np.mean(replicates))
                ) / spread
        _enumerated = bool(getattr(self, "_enumerate", False))
        _n_enumerated = 0
        if _enumerated:
            # EVERY DISTINCT ASSIGNMENT OF THE PERMUTED COLUMN, counted once.
            #
            # MEASURED on StataNow 19.5 (8 rows, four at x=1 and four at x=2): `permute x _b[x], enumerate:
            # regress y x` reports n = 70 = C(8,4), the number of DISTINCT assignments, and its table has NO
            # Monte Carlo columns (SE(p) and the CI are meaningless for an exact enumeration). Its p is c/n
            # -- the SAME rule the sampling path uses (see the block below), because Stata applies no
            # correction on either path.
            column_values = self._X[:, target]
            distinct = np.unique(column_values)
            if distinct.size > 1:
                multi = [int(np.sum(column_values == value)) for value in distinct]
                _n_enumerated = int(
                    math.factorial(n) // int(np.prod([math.factorial(c) for c in multi]))
                )
                observed_value = float(observed[target])
                extreme_lower = 0
                extreme_upper = 0
                for assignment in itertool_permutations(multi):
                    permuted[:, target] = assignment
                    statistic = float(_ols(permuted, self._y)[target])
                    if statistic <= observed_value + 1e-15:
                        extreme_lower += 1
                    if statistic >= observed_value - 1e-15:
                        extreme_upper += 1
                # STATUT REPORTS ONE-SIDED p BY DEFAULT: `c/n` for the lower and upper tails separately, and
                # the two-sided value is 2*min of them. MEASURED: c=44 and c=27 of n=70 give .6286 / .3857, whose
                # two-sided figure is .7714 -- which is what this package reports, so the one-sided pair is kept
                # in e() for comparison.
                self._p_lower = extreme_lower / _n_enumerated
                self._p_upper = extreme_upper / _n_enumerated
                self._p_two = 2.0 * min(self._p_lower, self._p_upper)
                pvalue = self._p_two
                self._reps = _n_enumerated

        # The covariance reported is the analytic OLS one; permute does not estimate
        # a VCE, it produces a p-value.
        residual = self._y - self._X @ observed
        dof = max(n - self._X.shape[1], 1)
        sigma2 = float(residual @ residual) / dof
        covariance = sigma2 * np.linalg.pinv(self._X.T @ self._X)

        result = self._results(
            observed,
            covariance,
            extra={
                "reps": self._reps,
                "seed": self._seed,
                "pvalue_permuted": pvalue,
                "permuted": self._permuted_name,
                # `standardize` REPLACES the reported statistic with Tstd = (T - mean(T_perm)) / sd(T_perm),
                # which is what Stata prints under the `Tstd(obs)` header; nan when the permutation
                # distribution has no spread (Stata prints a dot there).
                "standardized_permuted": getattr(self, "_standardized_observed", float("nan")),
                "note": (
                    "The permuted p-value depends on the random stream, so only its "
                    "magnitude is comparable to Stata's."
                ),
            },
        )
        return result


def estat_bootstrap(
    model: "Bootstrap",
    fitted: Any = None,
    *,
    level: float = 0.95,
    include_bca: bool = False,
) -> dict[str, Any]:
    """``estat bootstrap, all``: the four interval types Stata prints for a bootstrap result.

    Stata reports a Normal-based interval in the estimation table and offers Percentile, Bias-corrected and BCa through
    ``estat bootstrap, all``. MEASURED on StataNow 19.5 (200 rows, 50 reps, seed 1, ``bootstrap: regress y x``):

        plain and `bca` both report se .06314203 and interval [.4271537, .6746659] -- the NORMAL one
        `estat bootstrap, all` adds the BCa interval [.4332325, .6533967]

    So ``bca`` is an INTERVAL TYPE, not a variance switch, which is why the estimation table looks identical either
    way. ``include_bca`` computes the acceleration by the jackknife Stata uses:

        a = sum_i (mean(theta_dot) - theta_dot_i)^3 / (6 * (sum_i (mean - theta_dot_i)^2)^(3/2))

    where ``theta_dot_i`` is the estimate with observation ``i`` deleted. That is O(n) refits and therefore opt-in.

    The bias correction is the usual ``z0 = Phi^-1(#{theta*_b < theta_hat} / B)``; the adjusted levels are

        alpha_1 = Phi(z0 + (z0 + z_alpha) / (1 - a (z0 + z_alpha)))
        alpha_2 = Phi(z0 + (z0 - z_alpha) / (1 - a (z0 - z_alpha)))

    and without ``include_bca`` the acceleration term is zero, which collapses the two to the bias-corrected levels.
    """

    if fitted is None:
        fitted = model.fit()
    replicates = getattr(model, "_replicate_matrix", None)
    if replicates is None:
        raise ConsistencyError(
            "estat bootstrap: the model has no stored replicates; call fit() first"
        )
    observed = np.asarray(fitted.params, dtype=float).reshape(-1)
    names = [str(entry) for entry in getattr(fitted, "param_names", [])] or [
        f"b{index + 1}" for index in range(observed.size)
    ]

    probability = (1.0 - float(level)) / 2.0
    normal_critical = float(stats.norm.ppf(1.0 - probability))
    errors = np.asarray(fitted.bse, dtype=float).reshape(-1)
    normal_lower = observed - normal_critical * errors
    normal_upper = observed + normal_critical * errors

    rows: list[dict[str, Any]] = []
    for position, name in enumerate(names):
        draws = np.asarray(replicates[:, position], dtype=float)
        lower_p = float(np.quantile(draws, probability))
        upper_p = float(np.quantile(draws, 1.0 - probability))
        share_below = float(np.mean(draws < observed[position]))
        # A share of exactly 0 or 1 sends z0 to infinity; Stata clamps with the same 0.5/B correction.
        share_below = min(max(share_below, 0.5 / draws.size), 1.0 - 0.5 / draws.size)
        bias = float(stats.norm.ppf(share_below))
        alpha = float(stats.norm.cdf(2.0 * bias - normal_critical))
        beta = float(stats.norm.cdf(2.0 * bias + normal_critical))
        bc_lower = float(np.quantile(draws, alpha))
        bc_upper = float(np.quantile(draws, beta))
        row = {
            "name": name,
            "observed": float(observed[position]),
            "bias": float(draws.mean() - observed[position]),
            "std_err": float(errors[position]),
            "normal_lower": float(normal_lower[position]),
            "normal_upper": float(normal_upper[position]),
            "percentile_lower": lower_p,
            "percentile_upper": upper_p,
            "bc_lower": bc_lower,
            "bc_upper": bc_upper,
            "z0": bias,
        }
        if include_bca:
            acceleration = _bootstrap_acceleration(model, position)
            z_alpha = normal_critical
            z_alpha = normal_critical
            low = float(
                stats.norm.cdf(
                    bias
                    + (bias - z_alpha) / (1.0 - acceleration * (bias - z_alpha))
                )
            )
            high = float(
                stats.norm.cdf(
                    bias
                    + (bias + z_alpha) / (1.0 - acceleration * (bias + z_alpha))
                )
            )
            row["bca_lower"] = float(np.quantile(draws, low))
            row["bca_upper"] = float(np.quantile(draws, high))
            row["acceleration"] = acceleration
        rows.append(row)
    return {
        "level": float(level),
        "reps": int(replicates.shape[0]),
        "rows": rows,
    }


def _bootstrap_acceleration(model: "Bootstrap", position: int) -> float:
    """The BCa acceleration constant, by the delete-one jackknife Stata uses.

    ``a = sum (mean - theta_i)^3 / (6 * (sum (mean - theta_i)^2)^1.5)``. This refits the estimator once per observation,
    which is why `estat bootstrap` asks for it explicitly rather than always computing it.
    """

    count = int(model._y.size)
    deleted = np.empty(count, dtype=float)
    indices = np.arange(count)
    for index in range(count):
        keep = indices[indices != index]
        estimate = model._estimate(keep)
        deleted[index] = float(np.asarray(estimate, dtype=float).reshape(-1)[position])
    mean = float(deleted.mean())
    deviations = mean - deleted
    numerator = float(np.sum(deviations**3))
    denominator = 6.0 * float(np.sum(deviations**2)) ** 1.5
    if denominator == 0.0:
        return 0.0
    return numerator / denominator
