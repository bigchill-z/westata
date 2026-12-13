"""``suest`` -- seemingly unrelated estimation: stack several fits into one.

``suest.sthlp:84-88``:

    suest combines the estimation results -- parameter estimates and associated
    (co)variance matrices -- stored under namelist into one parameter vector and
    simultaneous (co)variance matrix of the sandwich/robust type.  This (co)variance
    matrix is appropriate even if the estimates were obtained on the same or on
    overlapping data.

That last sentence is the whole point. Stacking two OLS fits and taking their
``cov_params`` block-diagonally would assume the two samples' scores are uncorrelated --
false when the same observations feed both models. The SANDWICH form captures that
correlation through the outer product of each observation's stacked score:

    V = B (sum_i s_i s_i') B,     B = blockdiag((X_a'X_a)^-1, (X_b'X_b)^-1)
    s_i = (r_ai * x_ai, r_bi * x_bi)

with the two blocks of ``s_i`` evaluated on the SAME observation. That is what makes the
off-diagonal blocks informative rather than zero.

``suest.sthlp:99-102`` gives the one hard requirement: each model must produce
equation-level scores via ``predict, score``. In a linear model ``score`` is the residual
(``regress_postestimimation.sthlp:193``: "score is equivalent to residuals in linear
regression"), so the score contribution of observation ``i`` is ``residual_i * x_i``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Sequence

import numpy as np
import pandas as pd


@dataclass
class SuestResults:
    """Stacked parameter vector and simultaneous covariance; Stata ``suest``.

    Returned by :func:`suest`. Stacks several fits' parameters into one vector
    with a sandwich (robust) covariance appropriate even when the same or
    overlapping observations feed every model (``suest.sthlp:84-88``). The
    class exposes ``cov_params()``, ``test()`` and ``lincom()`` so the usual
    post-estimation commands work on the stacked result, and ``str()`` renders
    Stata's equation-grouped coefficient table.

    Attributes
    ----------
    params : ndarray
        All models' coefficients, concatenated in the order the models were
        given.
    covariance : ndarray
        The simultaneous sandwich covariance, spanning every coefficient;
        also reachable through ``cov_params()``.
    param_names : list of str
        Model-prefixed names (``"m1:x1"``), so a coefficient can be traced back
        to its equation.
    models : int
        How many fits were combined.
    n_observations : int
        Size of the shared estimation sample; also exposed as ``nobs`` for
        :func:`westata.postestimation.modeltests.hausman`.
    _df_resid : float
        Residual degrees of freedom carried from the components, exposed as
        ``df_resid`` (the smallest component's); used by ``test()``.
    level : float
        Confidence level as a fraction (Stata ``level(95)`` -> ``0.95``) for the
        printed interval.
    model_names : tuple of str
        Per-model labels for the ``Simultaneous results for ...`` headline and
        the equation groups.

    See Also
    --------
    suest : Build this result from several fits.
    westata.postestimation.modeltests.hausman : Specification test that accepts
        a stacked result.

    Notes
    -----
    Mirrors Stata's ``suest`` (``suest.sthlp``). The covariance is the sandwich
    ``B (sum_i s_i s_i') B`` with the per-observation scores of every model
    evaluated on the SAME row, which is what makes the cross-model blocks
    informative. Stata applies a small-sample factor ``n/(n-1)``, reproduced
    here; measured on StataNow 19.5 (300 rows, two regressions) all four
    standard errors were low by exactly 1.001670 = ``sqrt(n/(n-1))``.
    ``suest.sthlp:105-107`` advises fitting the components WITHOUT robust VCE,
    since ``suest`` supplies its own.

    Examples
    --------
    Pseudocode (not executed)::

        m1 = Regress.from_formula("y1 ~ x", data).fit()
        m2 = Regress.from_formula("y2 ~ x", data).fit()
        res = suest([m1, m2], names=["m1", "m2"])  # Stata: suest m1 m2
        res.test("m1:x = m2:x")                    # Stata: test m1:x = m2:x
    """

    params: np.ndarray
    covariance: np.ndarray
    param_names: list[str]
    models: int
    n_observations: int

    @property
    def nobs(self) -> int:
        """The observation count under the name `hausman` looks for.

        `hausman` reads `nobs` on both sides to size its degrees of freedom; `suest` results carry the
        same quantity as `n_observations`, so without this alias `hausman(consistent=suest(...), ...)`
        raised AttributeError before reaching any statistics.
        """

        return int(self.n_observations)
    #: Residual degrees of freedom carried from the components, used by :meth:`test`.
    _df_resid: float = 1.0
    #: Confidence level for the printed interval, Stata's ``level(#)``. MEASURED on StataNow 19.5
    #: (``suest m1 m2, level(90)``): only the interval columns move -- the header reads
    #: ``[90% conf. interval]`` and the two bounds change, while coefficients, standard errors, z and p do not.
    level: float = 0.95
    #: The per-model labels, for the "Simultaneous results for a, b" headline and the equation groups.
    model_names: tuple[str, ...] = ()

    def __len__(self) -> int:
        return int(self.params.size)

    def cov_params(self) -> np.ndarray:
        """The simultaneous covariance matrix, as a CALL.

        ``suest.sthlp:91-94`` names ``test``, ``testnl``, ``lincom`` and ``nlcom`` as the
        typical things to run after ``suest`` -- and they all reach for
        ``result.cov_params()``.  Exposing the matrix only as an attribute left all four
        unusable on the stacked result, which defeated the command's purpose.
        """

        return np.asarray(self.covariance, dtype=float)

    @property
    def df_resid(self) -> float:
        """Residual degrees of freedom of the SMALLEST component.

        A Wald test on the stacked vector needs one denominator; with components of
        different sizes the conservative choice is the fewest residual degrees of
        freedom, which is also what makes an F test no less powerful than it should be.
        """

        return float(self._df_resid)

    def test(self, *specs: Any, **kwargs: Any) -> Any:
        """Wald test across the stacked coefficients; Stata ``test`` after ``suest``.

        Hypotheses name coefficients with their model prefix, e.g.
        ``test "m1:x1 = m2:x2"``.

        Parameters
        ----------
        *specs : Any
            Restriction specifications forwarded to
            :func:`westata.postestimation.api.test_as_stata`; coefficients are
            named with their model prefix (``"m1:x1 = m2:x2"``).
        **kwargs : Any
            Additional options forwarded to ``test_as_stata``.

        Returns
        -------
        Any
            The Wald-test result (``WaldTest``), with ``statistic``, ``df`` and
            ``pvalue``.

        Notes
        -----
        ``suest.sthlp:91-94`` names ``test``, ``testnl``, ``lincom`` and
        ``nlcom`` as the commands to run after ``suest``; all reach
        ``cov_params()``, which is why this method delegates through the
        standard API.
        """

        from westata.postestimation.api import test_as_stata

        return test_as_stata(self, *specs, **kwargs)

    def lincom(self, expression: str, **kwargs: Any) -> Any:
        """Linear combination of the stacked coefficients; Stata ``lincom`` after ``suest``.

        Parameters
        ----------
        expression : str
            The linear combination, naming coefficients with their model
            prefix (e.g. ``"m1:x1 - m2:x1"``).
        **kwargs : Any
            Additional options forwarded to ``lincom_as_stata``.

        Returns
        -------
        LincomResults
            The linear-combination result (``estimate``, ``std_err``, ``pvalue``).
        """

        from westata.postestimation.api import lincom_as_stata

        return lincom_as_stata(self, expression, **kwargs)

    def to_frame(self) -> pd.DataFrame:
        """The covariance matrix as a labelled DataFrame."""

        return pd.DataFrame(
            self.covariance, index=self.param_names, columns=self.param_names
        )

    def __str__(self) -> str:
        """Stata's coefficient table, captured from ``suest m1 m2`` in round 221::

            Simultaneous results for m1, m2                            Number of obs = 300

            ------------------------------------------------------------------------------
                         |               Robust
                         | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
            -------------+----------------------------------------------------------------
            m1_mean      |
                      x1 |   .5961799   .0607469     9.81   0.000     .4771183    .7152416
                   _cons |   .9547263    .057704    16.55   0.000     .8416285    1.067824

        THE PARAMETERS ARE GROUPED BY EQUATION. Stata stacks a ``mean`` and a ``lnvar`` equation per model and prints
        the equation name on its own line before its coefficients. This package's components carry no log-variance
        parameter, so each model contributes one group -- but the grouping is rendered anyway, because the group
        header is part of the output and a reader needs to know which equation a coefficient belongs to.
        """

        from scipy import stats as _stats

        standard_errors = np.sqrt(np.diag(np.asarray(self.covariance, dtype=float)))
        critical = float(_stats.norm.ppf(0.5 + self.level / 2.0))
        percent = f"[{self.level * 100:g}% conf. interval]"

        rule = "-" * 78
        split = "-" * 13 + "+" + "-" * 64
        headline = f"Simultaneous results for {', '.join(self.model_names)}"
        lines = [
            "",
            f"{headline:<58}Number of obs = {self.n_observations}",
            "",
            rule,
            f"{'':>13}|{'Robust':>20}",
            f"{'':>13}|{'Coefficient':>12}{'std. err.':>12}{'z':>7}{'P>|z|':>8}{percent:>21}",
            split,
        ]

        order: list[str] = []
        grouped: dict[str, list[int]] = {}
        for position, name in enumerate(self.param_names):
            group = name.split(":", 1)[0] if ":" in name else ""
            if group not in grouped:
                grouped[group] = []
                order.append(group)
            grouped[group].append(position)

        for group in order:
            lines.append(f"{group + '_mean':<13}|")
            for position in grouped[group]:
                label = self.param_names[position].split(":", 1)[-1]
                estimate = float(self.params[position])
                error = float(standard_errors[position])
                statistic = estimate / error if error > 0.0 else float("nan")
                pvalue = float(2.0 * _stats.norm.sf(abs(statistic)))
                lower = estimate - critical * error
                upper = estimate + critical * error
                lines.append(
                    f"{label:>13}|{estimate:>12.7f}{error:>12.7f}"
                    f"{statistic:>7.2f}{pvalue:>8.3f}{lower:>12.7f}{upper:>12.7f}"
                )
            lines.append(split)

        return chr(10).join(lines)

    def to_dict(self) -> dict[str, float]:
        """The stacked coefficients under their model-prefixed names."""

        return {
            name: float(value)
            for name, value in zip(self.param_names, self.params)
        }


def _design(result: Any) -> np.ndarray:
    """The model matrix of a fit, as a plain 2-D array."""

    stored = getattr(result, "design_matrix", None)
    if stored is None:
        raise NotImplementedError(
            "suest needs each model's design matrix; this result did not retain one.  "
            "Stata's requirement is that predict, score works after every estimation "
            "command (suest.sthlp:99-102), and building the score needs the regressors."
        )
    return np.asarray(stored[0], dtype=float)


def _scores(result: Any, count: int) -> np.ndarray:
    """Observation-level score contributions, one row per observation.

    For a linear model the score is the residual times the regressor
    (``regress_postestimation.sthlp:193``), which is what ``predict, score`` returns.
    """

    residuals = np.asarray(result.resid, dtype=float).reshape(-1)
    design = _design(result)
    if residuals.size != design.shape[0]:
        raise ValueError(
            "suest: the residual vector has "
            f"{residuals.size} entries for {design.shape[0]} design rows"
        )
    if design.shape[0] != count:
        raise ValueError(
            "suest: this model has "
            f"{design.shape[0]} observations but the shared frame has {count}; align "
            "them on the same estimation sample first"
        )
    return design * residuals.reshape(-1, 1)


def _sandwich(scores: np.ndarray, bread: np.ndarray) -> np.ndarray:
    """``B (s's) B`` with ``B`` block diagonal."""

    meat = scores.T @ scores
    return bread @ meat @ bread


def _clustered_meat(scores: np.ndarray, labels: np.ndarray) -> np.ndarray:
    """``Σ_c (Σ_{i in c} s_i)(Σ_{i in c} s_i)'`` -- the clustered meat.

    ``suest.sthlp:108-109``: "suest returns the robust VCE, allows the vce(cluster
    clustvar) option".  Clustering aggregates each observation's stacked score WITHIN its
    cluster before taking the outer product, which is what lets the covariance reflect
    correlation among observations that share a cluster.

    Summing first and squaring once -- rather than summing the outer products -- is the
    whole difference: it lets the within-cluster scores cancel, which is exactly the
    dependence the unclustered meat ignores.
    """

    unique = pd.unique(labels)
    aggregated = np.empty((len(unique), scores.shape[1]), dtype=float)
    for position, cluster in enumerate(unique):
        aggregated[position] = scores[labels == cluster].sum(axis=0)
    return aggregated.T @ aggregated


def suest(
    models: Sequence[Any],
    *,
    names: Sequence[str] | None = None,
    cluster: Any = None,
    level: float = 0.95,
    eform: bool = False,
) -> SuestResults:
    """Stack several fits into one simultaneous covariance; Stata ``suest``.

    ``suest`` combines estimation results -- parameters and (co)variance
    matrices -- into one parameter vector and a sandwich/robust (co)variance
    appropriate even on the same or overlapping data (``suest.sthlp:84-88``).
    Each model must produce equation-level scores via ``predict, score``; in a
    linear model that is the residual times the regressor
    (``regress_postestimation.sthlp:193``). Option mapping: Stata
    ``suest m1 m2, vce(cluster c)`` becomes ``cluster=c``; ``level(#)`` becomes
    ``level=#``. ``eform`` is refused, as Stata refuses it.

    Parameters
    ----------
    models : sequence of fitted results
        Two or more fitted linear results, all on the SAME observations, each
        retaining a design matrix and residuals (so scores can be built).
    names : sequence of str or None, optional
        Labels for each model; defaults to ``model1``, ``model2``, ... These
        prefix the stacked coefficient names and form the headline.
    cluster : array_like or None, optional
        Cluster labels, giving Stata's ``vce(cluster clustvar)`` form
        (``suest.sthlp:108-109``). Each observation's stacked score is summed
        within its cluster before the outer product, so the covariance reflects
        within-cluster dependence.
    level : float, default=0.95
        Confidence level as a fraction (Stata ``level(95)`` -> ``0.95``) for the
        printed intervals.
    eform : bool, default=False
        Stata's ``, eform``. Refused with ValueError: measured on StataNow 19.5,
        ``suest m1 m2, eform`` fails with ``option eform not allowed`` (r(198)),
        because a suest result stacks both mean and log-variance equations and
        one exponential cannot apply to both.

    Returns
    -------
    SuestResults
        Carries ``params``, ``covariance``, ``param_names`` (model-prefixed),
        ``models`` and ``n_observations``; exposes ``cov_params()``, ``test()``
        and ``lincom()`` for the standard post-estimation commands.

    Raises
    ------
    NotImplementedError
        A model cannot produce scores -- a non-linear estimator whose score is
        not the residual, or one without a retained design matrix.
    ValueError
        Fewer than two models were given, their sample sizes differ, a design
        block is singular, cluster labels do not match the sample, or
        ``eform=True``.

    See Also
    --------
    SuestResults : The returned stacked result.
    westata.postestimation.modeltests.hausman : Can compare two stacked results.

    Notes
    -----
    Mirrors Stata's ``suest`` (``suest.sthlp``). The sandwich is
    ``B (sum_i s_i s_i') B`` with the two blocks of ``s_i`` evaluated on the
    SAME observation, which is what makes the off-diagonal blocks informative;
    clustered meat sums scores within cluster before squaring. Stata's
    small-sample factor ``n/(n-1)`` is applied: measured on StataNow 19.5 (300
    rows, two regressions) all four standard errors were low by exactly
    1.001670 = ``sqrt(n/(n-1))`` without it. ``suest.sthlp:105-107`` advises
    fitting components WITHOUT ``vce(robust)``/``vce(cluster)``; the sandwich
    built here uses only residuals and design, so it is robust regardless.

    Examples
    --------
    Pseudocode (not executed)::

        m1 = Regress.from_formula("y1 ~ x", data).fit()
        m2 = Regress.from_formula("y2 ~ x", data).fit()
        res = suest([m1, m2], names=["m1", "m2"], cluster=groups)
        # Stata: suest m1 m2, vce(cluster g)
        res.cov_params().shape, res.param_names
    """

    if eform:
        # STATA REFUSES THIS, so accepting it would be an invented difference. MEASURED on StataNow 19.5:
        # `suest m1 m2, eform` fails with `option eform not allowed` (r(198)). The reason is visible in the
        # output itself -- a suest result carries a `mean` equation and a `lnvar` equation per model, and
        # exponentiating a log-variance is not the same transform as exponentiating a mean coefficient.
        raise ValueError(
            'suest: option eform not allowed (Stata: r(198)). A suest result stacks both the mean and the'
            ' log-variance equations of every model, and one exponential cannot apply to both.'
        )
    if len(models) < 2:
        raise ValueError(
            "suest combines two or more estimation results; got "
            f"{len(models)} (suest.sthlp:84-88)"
        )
    labels = list(names) if names is not None else [
        f"model{index + 1}" for index in range(len(models))
    ]
    if len(labels) != len(models):
        raise ValueError(
            f"suest: {len(labels)} names for {len(models)} models"
        )

    sample_sizes = {int(np.asarray(model.resid).size) for model in models}
    if len(sample_sizes) != 1:
        raise ValueError(
            "suest: every model must use the same estimation sample; got sizes "
            f"{sorted(sample_sizes)}"
        )
    count = sample_sizes.pop()

    cluster_labels = None
    if cluster is not None:
        cluster_labels = np.asarray(cluster).reshape(-1)
        if cluster_labels.size != count:
            raise ValueError(
                f"suest: {cluster_labels.size} cluster labels for {count} observations"
            )

    # Stack the scores observation by observation, so the cross-model blocks of the meat
    # carry the correlation between the two fits' contributions from the SAME row.
    stacked_scores = np.column_stack(
        [_scores(model, count) for model in models]
    )

    params: list[np.ndarray] = []
    bread_blocks: list[np.ndarray] = []
    param_names: list[str] = []
    for label, model in zip(labels, models):
        design = _design(model)
        gram = design.T @ design
        try:
            bread = np.linalg.inv(gram)
        except np.linalg.LinAlgError as error:
            raise ValueError(
                f"suest: the design matrix of {label!r} is singular, so its parameter "
                "block cannot be inverted"
            ) from error
        bread_blocks.append(bread)
        coefficients = np.asarray(model.params, dtype=float).reshape(-1)
        if coefficients.size != design.shape[1]:
            raise ValueError(
                f"suest: {label!r} has {coefficients.size} coefficients for "
                f"{design.shape[1]} design columns"
            )
        params.append(coefficients)
        for name in model.param_names:
            param_names.append(f"{label}:{name}")

    bread = np.zeros((stacked_scores.shape[1], stacked_scores.shape[1]))
    cursor = 0
    for block in bread_blocks:
        size = block.shape[0]
        bread[cursor : cursor + size, cursor : cursor + size] = block
        cursor += size

    if cluster_labels is None:
        meat = stacked_scores.T @ stacked_scores
    else:
        meat = _clustered_meat(stacked_scores, cluster_labels)
    # STATA APPLIES A SMALL-SAMPLE FACTOR n/(n-1) THAT THIS PACKAGE WAS OMITTING. MEASURED on StataNow 19.5
    # (300 rows, two regressions): all four standard errors were low by exactly 1.001670, and
    # sqrt(n/(n-1)) = 1.00167084. The ratio is the same for every coefficient, which is what identifies it as a
    # scale correction rather than an error in the scores.
    correction = float(count) / max(float(count) - 1.0, 1.0)
    covariance = bread @ meat @ bread * correction
    # The denominator for a joint Wald test: the smallest component's residual df.
    residual_df = min(
        float(getattr(model, "df_resid", count - 1)) for model in models
    )
    return SuestResults(
        params=np.concatenate(params),
        covariance=covariance,
        param_names=param_names,
        models=len(models),
        n_observations=count,
        _df_resid=residual_df,
        level=float(level),
        model_names=tuple(labels),
    )
