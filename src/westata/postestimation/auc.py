"""``estat auc`` -- the area under the ROC curve, after ``logit``/``probit``.

``logit_estat.ado:19-21`` dispatches the subcommand to ``lroc, nograph``:

    else if `"`key'"' == bsubstr("auc",1,max(3,`lkey')) {
        CheckForBad `rest'
        lroc, nograph, `rest'
    }

and ``lroc.ado:47-49`` computes the area by trapezoid integration of the ROC curve:

    replace `p' = sum((`spec' - `spec'[_n-1]) * (`sens' + `sens'[_n-1]))
    return scalar area = `p'[_N]/2

That integral is identically the Mann-Whitney U statistic divided by the product of the
two group sizes, and it is computed in that form here: the rank expression is
numerically stable, needs no sort-and-trapezoid bookkeeping, and can be checked against
``scipy.stats.mannwhitneyu`` instead of against itself.

Ties matter.  ``lroc`` iterates over distinct PREDICTED PROBABILITIES, so observations
sharing a predicted value form one point of the curve.  The average-rank form used here
handles that automatically -- which is why the two agree exactly rather than only when
the predictions are distinct.
"""

from __future__ import annotations

from typing import Any, Mapping

import numpy as np

from westata.errors import ConsistencyError

__all__ = ["AucResults", "estat_auc"]

#: Model names whose ``estat`` program dispatches ``auc`` to ``lroc``.
#: ``probit.ado:259`` records ``e(estat_cmd) = "probit_estat"``, which forwards to the
#: same machinery; ``ologit.ado`` sets no ``estat_cmd`` and has no ``auc`` section.
_AUC_MODELS = ("logit", "probit")


class AucResults:
    """Result of Stata's ``estat auc`` / ``lroc`` (area under the ROC curve).

    Attributes
    ----------
    area : float
        Area under the ROC curve, as ``r(area)``.  ``0.5`` means the model ranks
        no better than chance; ``1.0`` is perfect separation.  Equivalent to
        the Mann-Whitney U statistic divided by the product of the two group
        sizes (ties handled by average ranks).
    n : int
        Number of observations the curve was built on, as ``r(N)``.

    See Also
    --------
    estat_auc : Compute this result after a ``logit`` or ``probit`` fit.

    Notes
    -----
    Corresponds to Stata's ``lroc`` (which ``estat auc`` dispatches to with
    ``nograph``).  The area is computed in the stable average-rank form rather
    than sort-and-trapezoid, and was MEASURED against StataNow 19.5: ``lroc,
    nograph`` gave 0.71339286, matching Stata exactly.

    Examples
    --------
    Pseudocode (not executed)::

        model = Logit.from_formula("y ~ x1 + x2", data).fit()
        res = estat_auc(model)             # Stata: estat auc
        res.area, res.n
    """

    __slots__ = ("area", "n")

    def __init__(self, *, area: float, n: int) -> None:
        self.area = float(area)
        self.n = int(n)

    def __str__(self) -> str:
        # ``lroc.ado:52-53``: local area : di %6.4f return(area)
        #                   local note `"Area under ROC curve = `area'"'
        return f"Area under ROC curve = {self.area:6.4f}"

    def to_dict(self) -> dict[str, float]:
        """Flatten to the ``r()`` names ``lroc`` returns."""

        return {"area": self.area, "N": float(self.n)}


def estat_auc(
    result: Any,
    *,
    all: bool = False,
    beta: Any = None,
    outcome: Any = None,
) -> AucResults:
    """Area under the ROC curve after ``logit``/``probit``; Stata ``estat auc``.

    ``estat auc`` dispatches to ``lroc, nograph`` (``logit_estat.ado:19-21``).
    The area is the Mann-Whitney U statistic normalised by the group sizes;
    ``all`` scores the pre-subset data and ``beta`` substitutes a coefficient
    vector the way Stata's ``lroc y, beta(b)`` does.

    Parameters
    ----------
    result : fitted binary-outcome result
        A fitted ``logit``/``probit`` result (``e(cmd)`` in Stata terms).
    all : bool, default=False
        Score every observation in the data rather than the estimation sample
        (``lroc, all``).  Uses the pre-subset ``source_data``.
    beta : mapping or sequence, optional
        Coefficients to score with instead of the fitted ones -- Stata's
        ``lroc y, beta(b)``.  A mapping from term name to value (matching
        Stata's requirement that terms be labelled, ``lroc.sthlp:118-122``),
        or a sequence aligned with ``result.param_names``.
    outcome : array-like, optional
        The response, required with ``beta=`` the way Stata requires the
        dependent variable to follow the command (``lroc y, beta(b)``).
        Defaults to the model's own response.

    Returns
    -------
    AucResults
        ``.area`` is the ROC area (``r(area)``), ``.n`` the observation count
        (``r(N)``).  ``str(...)`` prints Stata's one-line note; ``.to_dict()``
        gives ``{"area", "N"}``.

    Raises
    ------
    NotImplementedError
        The result is not a ``logit``/``probit`` fit (Stata dispatches ``auc``
        only for those estimators).
    ValueError
        ``beta`` cannot be interpreted as labelled coefficients or is the
        wrong length.
    ConsistencyError
        ``all=True`` was requested but the pre-subset data or design matrix
        was not retained.

    See Also
    --------
    AucResults : The returned result object.

    Notes
    -----
    ``beta=`` is what makes ``lroc`` usable for a model other than the last fitted one. MEASURED on
    StataNow 19.5 (300 rows):
    ``lroc, nograph`` 0.71339286; ``lroc y, beta(e(b))`` 0.71339286 (identical, as it must be);
    ``lroc y, beta(b2))`` with ``b2[x1] = 0.4`` 0.70866071. So the supplied vector genuinely replaces
    the fitted one rather than being ignored.

    Examples
    --------
    Pseudocode (not executed)::

        model = Logit.from_formula("y ~ x1 + x2", data).fit()
        res = estat_auc(model, all=True)   # Stata: lroc, all nograph
        res.area
    """

    model_name = str(getattr(result, "model_name", "") or "").strip().lower()
    if model_name not in _AUC_MODELS:
        raise NotImplementedError(
            "estat auc is only available after logit or probit: Stata dispatches it "
            "from logit_estat.ado:19-21 (which serves both) to lroc, and ologit sets "
            f"no e(estat_cmd) at all; got a {model_name or 'non-binary'} result"
        )

    # ``all`` COMPUTES OVER EVERY OBSERVATION IN THE DATA, not just the estimation sample.
    # ``lroc.sthlp:41,108``: "compute area under ROC curve and graph curve for all observations in the
    # data". MEASURED on StataNow 19.5 with the fit restricted to ``if x2 > -2``:
    #   lroc, nograph          area = 0.70940767
    #   lroc, all nograph      area = 0.70807658
    # The extra rows come from ``result.source_data`` (the pre-subset frame), which is the same
    # mechanism `estat classification, all` uses.
    if all:
        frame = getattr(result, "source_data", None)
        stored = getattr(result, "design_matrix", None)
        if frame is None or stored is None:
            raise ConsistencyError(
                "estat auc, all: the result does not retain the full data frame, so the observations "
                "outside the estimation sample cannot be scored"
            )
        response = getattr(result, "response_name", None) or str(
            getattr(result, "e", {}).get("depvar", "") or ""
        )
        design_names = [str(name) for name in stored[1]]
        covariates = [name for name in design_names if name in frame.columns]
        if not response or response not in frame.columns:
            raise ConsistencyError(
                "estat auc, all: the dependent variable is not in the retained frame"
            )
        subset = frame[[response, *covariates]].dropna()
        if covariates:
            from westata.formula.factor import build_design as _build_design

            design, _, _ = _build_design(
                f"{response} ~ " + " + ".join(covariates), subset
            )
        else:  # pragma: no cover - every supported model keeps at least a constant
            design = np.ones((len(subset), 1), dtype=float)
        from westata.postestimation.predict import predict as _predict

        observed = np.asarray(subset[response], dtype=float).reshape(-1)
        fitted = np.asarray(_predict(result, design, kind="pr"), dtype=float).reshape(-1)
    else:
        fitted = np.asarray(result.fittedvalues, dtype=float).reshape(-1)
        residual = np.asarray(result.resid, dtype=float).reshape(-1)
        observed = fitted + residual

    # ``beta`` SCORES WITH SUPPLIED COEFFICIENTS instead of the fitted ones, which is what makes
    # ``lroc`` usable "for models other than the last fitted model" (``lroc.sthlp:118-123``).
    # MEASURED on StataNow 19.5 (300 rows): ``lroc, nograph`` gives 0.71339286 and
    # ``lroc y, beta(e(b))`` gives the same; setting ``b2[x1] = 0.4`` gives 0.70866071, so the
    # vector genuinely replaces the fitted one rather than being ignored.
    if beta is not None:
        stored = getattr(result, "design_matrix", None)
        if stored is None:
            raise ConsistencyError(
                "estat auc: the result does not retain its design matrix, so supplied coefficients "
                "cannot be applied to the covariates"
            )
        design_fit, design_names = stored
        design_names = [str(name) for name in design_names]
        # WHEN `all` IS ASKING, THE ROWS ARE THE WHOLE-DATA ONES, so the supplied coefficients must be
        # applied to THAT design; using the fitted matrix here made the two vectors disagree in length
        # (292 against 300 in the failing case). `all` and `beta` are orthogonal: one picks rows, the
        # other picks coefficients.
        if all:
            design_fit = design
        if isinstance(beta, Mapping):
            supplied = np.array(
                [float(beta.get(name, 0.0)) for name in design_names], dtype=float
            )
            missing = [name for name in beta if name not in design_names]
            if missing:
                raise ConsistencyError(
                    f"estat auc: beta names {missing!r} are not terms of the fitted model "
                    f"({design_names})"
                )
        else:
            supplied = np.asarray(beta, dtype=float).reshape(-1)
            if supplied.size != len(design_names):
                raise ConsistencyError(
                    f"estat auc: beta has {supplied.size} entries but the model has "
                    f"{len(design_names)} terms"
                )
        # `lroc y, beta(b)` requires the dependent variable explicitly in Stata, so an explicit
        # `outcome` here is honoured; without one the model's own response is reused.
        if outcome is not None:
            observed = np.asarray(outcome, dtype=float).reshape(-1)
            if observed.size != design_fit.shape[0]:
                raise ConsistencyError(
                    f"estat auc: outcome has {observed.size} entries but the estimation sample "
                    f"has {design_fit.shape[0]} rows"
                )
        index = design_fit @ supplied[: design_fit.shape[1]]
        family = str(getattr(result, "model_name", "") or "").strip().lower()
        if family == "probit":
            from scipy.stats import norm as _norm

            fitted = np.asarray(_norm.cdf(index), dtype=float)
        else:
            fitted = 1.0 / (1.0 + np.exp(-np.clip(index, -700.0, 700.0)))

    outcome = (observed != 0).astype(int)

    positive = fitted[outcome == 1]
    negative = fitted[outcome == 0]
    if positive.size == 0 or negative.size == 0:
        raise ValueError(
            "estat auc needs both outcomes present: the ROC curve is undefined when "
            f"only one class occurs ({int(positive.size)} positive, "
            f"{int(negative.size)} negative)"
        )

    # Average ranks handle ties the way the curve does: observations sharing a
    # predicted probability form a single ROC point, so they must not be ordered
    # arbitrarily among themselves.
    ranks = _average_ranks(np.concatenate([positive, negative]))
    positive_rank_sum = float(np.sum(ranks[: positive.size]))
    u_statistic = positive_rank_sum - positive.size * (positive.size + 1) / 2.0
    area = u_statistic / (positive.size * negative.size)

    return AucResults(area=float(area), n=int(outcome.size))


def _average_ranks(values: np.ndarray) -> np.ndarray:
    """Ranks with ties replaced by their average (1-based)."""

    order = np.argsort(values, kind="mergesort")
    sorted_values = values[order]
    ranks = np.empty(values.size, dtype=float)

    position = 0
    while position < sorted_values.size:
        end = position
        while end + 1 < sorted_values.size and sorted_values[end + 1] == sorted_values[position]:
            end += 1
        # 1-based average rank for the run [position, end].
        average = (position + end) / 2.0 + 1.0
        ranks[order[position : end + 1]] = average
        position = end + 1
    return ranks
