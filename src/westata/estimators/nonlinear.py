"""Nonlinear least squares (``nl``) and the stochastic frontier (``frontier``).

======================  ==================================================
westata                 Stata
======================  ==================================================
``Nl``                  ``nl``
``Frontier``            ``frontier`` (half-normal only)
======================  ==================================================

``nl``
------
Stata writes the model with the parameters in braces::

    nl (y = {b0} * exp(-{b1} * x))

westata spells the same formula ``"y = {b0} * exp(-{b1} * x)"``.  The braces are
replaced by plain identifiers so the right-hand side parses as a Python
expression, and the expression is then validated against an explicit ``ast``
node whitelist and *interpreted* -- ``eval``, ``exec`` and ``compile`` are never
called, so the formula cannot reach the interpreter.  ``__import__('os')``,
attribute access, comprehensions, lambdas, conditionals, subscripts and any
function outside the whitelist are rejected with :class:`ValueError` before a
single observation is touched.  This mirrors
:mod:`westata.postestimation.nonlinear`, which draws the same boundary for
``nlcom``/``testnl``.

The parameters are reported with the leading slash Stata prints (``/b0``,
``/b1``).  Point estimates minimise the residual sum of squares; inference uses
the usual Gauss-Newton covariance ``s^2 (J'J)^-1`` with ``s^2 = RSS/(n-k)`` and
``J`` the central-difference Jacobian of the prediction.  ``J'J`` is **never
formed**: it is computed from the QR factor of the **column-normalised**
Jacobian after a rank test in that normalised space, because a conditioned but
perfectly estimable design (``{b0} + {b1}*weight + {b2}*weight^2``:
``cond(J) = 1.6e8``) makes ``pinv(J'J)`` drop a direction that Stata keeps, which
reported ``se(/b0) = 3.95e-07`` for Stata's ``5.77``.  A genuinely
rank-deficient Jacobian raises :class:`~westata.errors.ConsistencyError` instead
of inventing a standard error.

**The rank test is scale-free, in two places.**  Two separate things had to become
dimensionless.

*The criterion.*  Rank is decided on ``J_n = J D^-1`` with ``D = diag(||J[:,k]||)``,
so the singular values are those of a unit-column matrix and the decision does not
move when a variable's units change.  A test on the raw singular values of ``J`` is
a statement about the caller's units: rescaling ``u`` in
``{b0} + {b1}*u + {b2}*u^2`` by ``1e3`` leaves ``cond(J_n) = 65.26`` bit-for-bit
unchanged while the raw ``s_min/s_max`` moves from ``6.25e-09`` to ``4.97e-03``, so
a raw test accepts the original and refuses the rescaled model -- the same
identifiable model, two answers.

*The tolerance, and why not simply rescale by ``s_max``.*  Column normalisation
alone is not enough, because it also changes how the differencing noise propagates.
Each column is a central difference with absolute error about
``eps * ||f|| / h`` -- a constant, independent of the parameter's scale -- and
dividing by ``||J[:,k]||`` turns that into a *relative* error of
``eps * ||f|| / (h ||J[:,k]||)``.  A regressor entered at ``1e-6`` scale therefore
arrives in ``J_n`` with a large relative error even though the model is fine, and an
exactly collinear pair entered at that scale produces a spurious singular value of
about ``8e-6`` instead of ``0``.  The tolerance is consequently built *per column*
from that noise floor, ``||E||_F`` over the normalised matrix, and never from
``s_max`` times a relative constant: measuring against ``s_max`` is what made the
earlier guard flip with units, and measuring against a fixed relative constant is
what let small-scale collinearity through.  Both are covered by
``tests/test_nl.py::test_nl_rank_test_is_scale_free`` and
``::test_nl_scale_free_rank_test_still_catches_exact_collinearity``.

Unconstrained fits try Gauss-Newton from the supplied values, with zero
for unspecified parameters. A coordinate search supplies a backup start
for Levenberg-Marquardt if the iteration fails or ends above the best
residual sum of squares seen in the search.

**Centred versus uncentred sums of squares.**  Stata decides from the model
specification whether the fit "contains a constant term": a parameter that
appears as a bare additive term (``{b0}`` in ``{b0} + {b1}*x``) is a constant,
while ``{b0}*exp(...)`` is not.  When there is no constant, Stata reports the
*uncentred* total sum of squares, ``sum(y^2)``.  That is why the captured
``nl_0`` output has ``Total 1017.4143 = Model 1010.4869 + Residual 6.9274269``
and ``R-squared .9932``: the centred total for that sample is only ~810 and
would print ``.9914``.  ``e(df_m)`` is ``k - 1`` with a constant and ``k``
without, and the adjusted R-squared uses ``(n - c)/(n - k)`` with ``c`` the
constant indicator.  A ``{b0} + {b1}*x`` model therefore reproduces ``regress``
exactly, including ``e(r2)`` and the SS decomposition.

``e(deviance)`` is Stata's "Res. dev." -- the residual deviance ``-2 lnL``
evaluated at the NLS estimate with the maximum-likelihood scale
``sigma^2 = RSS/n`` (not ``RSS/(n-k)``, which belongs to ``e(rmse)``).  Against
``nl_0`` this gives ``-279.1251`` exactly.

``frontier``
------------
The normal/half-normal stochastic production frontier

    y = x'b + v - u,     v ~ N(0, sigma_v^2),   u ~ |N(0, sigma_u^2)|

with the composed error ``e = y - x'b`` and ``sigma^2 = sigma_v^2 + sigma_u^2``
has the observation-level log-likelihood

    lnf = ln 2 - ln sigma + ln phi(e/sigma) + ln Phi(-e * lambda / sigma),
    lambda = sigma_u / sigma_v.

The tail term is evaluated with :func:`scipy.stats.norm.logcdf`; forming
``ln(Phi(z))`` directly underflows to ``-inf`` for ``z < -37`` and would silently
truncate the sample.

Parameters are estimated in Stata's own ``/lnsig2v``, ``/lnsig2u``
parameterisation -- a bijective reparameterisation of ``(sigma2, lambda)``, since
``sigma2 = exp(lnsig2v) + exp(lnsig2u)`` and ``lambda = sqrt(exp(lnsig2u -
lnsig2v))``.  It is used because it is the parameterisation Stata's output
reports, so the coefficient table can be compared line by line with the fixture.
``e()`` carries the derived ``sigma_u``, ``sigma_v``, ``sigma2`` and ``lambda``.

For unweighted, unconstrained production frontiers with a constant and
scalar variances, the default half-normal and exponential fits use residual
moments and Newton iterations with Stata's observed information. The BFGS
path differentiates the gradient for scalar variances and remains available
for tighter optimisation on weakly identified samples.

``lambda`` (``sigma_u/sigma_v``) is a ratio, so the delta-method standard error
of a *ratio* is not what Stata prints for it; westata reports the ratio and its
point estimate only, and does not invent a delta-method standard error for it
(the same reason Stata's ``sigma_u``/``sigma_v`` do get one but ``lambda`` is
reported against ``/lnsig2v``/``/lnsig2u``).

``nl``'s variance estimators
----------------------------
``nl.sthlp`` documents ``vce(vcetype)`` with ``gnr`` (the default), ``robust``,
``hc2``, ``hc3``, ``hac`` and ``cluster``, and stores ``e(vce)``/``e(vcetype)``.
An earlier version of this module refused every choice but the default on the
claim that "Stata's nl has no vce() option".  That claim was simply false:
``nl.ado:225-226`` parses ``argopt(CLuster HAC) opt(GNR Robust HC2 HC3)`` and
``nl.ado:1103-1124`` posts ``e(vce)``/``e(vcetype)``.  The refusal was a
westata-only gap, so it is gone.

All four non-HAC estimators are sandwiches around the same bread, the inverse of
the Gauss-Newton cross-product:

    V = (J'J)^-1 [ sum_i w_i u_i^2 j_i j_i' ] (J'J)^-1 * factor

with ``J`` the Jacobian of the prediction, ``u`` the residual, ``j_i`` row ``i``
of ``J`` and ``w_i`` the leverage weight.  ``hac`` is still refused (it needs the
time-series kernel and Stata forbids weights with it); the message says so rather
than claiming the option does not exist.

The ``factor`` and the leverage are MEASURED against a live StataNow 19.5, not
taken from a textbook -- the same discipline that was forced on ``tobit`` and
NB1, where the textbook ``n/(n-k)`` turned out to be wrong.  The method: rebuild
the raw sandwich **at Stata's own ``e(b)``**, then solve for the scalar ``c`` each
printed SE implies via ``c = V_stata[j,j] / raw[j,j]``.  Nothing is re-fitted, so
an optimiser difference cannot contaminate the factor.

On ``nl (price = {b0}*exp({b1}*mpg))`` (74 obs, 2 parameters) the implied scalars
are:

* ``robust``: ``1.02777787, 1.02777785`` -- both ``n/(n-k) = 74/72 = 1.027777778``
  to 9 digits;
* ``hc2``/``hc3``: ``1.000000094`` -- i.e. **1**, no scalar at all;
* ``cluster`` (``foreign``, ``G = 2``): ``2.027779, 2.027778`` -- both
  ``G/(G-1) * (n-1)/(n-k) = 2 * 73/72 = 2.027777778``.

The cluster factor is the one that had to be fought for, because three plausible
candidates sit within 0.02% of each other:

=========================  ==================  ===============
candidate                  G=2, n=74 value     max |SE| error
=========================  ==================  ===============
``G/(G-1)``                2.000000000         1.29e-02
``G/(G-1) * n/(n-1)``      2.027397260         3.34e-04
``G/(G-1) * n/(n-k)``      2.105263158         1.27e-02
``G/(G-1) * (n-1)/(n-k)``  2.027777778         5.26e-06
=========================  ==================  ===============

``auto.dta`` has only two clusters, so a single sample cannot separate the middle
two.  The discrimination therefore comes from a sweep over ``G = 2,3,4,5,6,10,20``
crossed with ``k = 2,3`` on synthetic samples (20-25 observations per cluster):

================================  ==========================
``G/(G-1)`` alone                 residual 6.3e-03 - 8.5e-03
``G/(G-1) * n/(n-1)``             3.5e-05 - 1.5e-04
``G/(G-1) * n/(n-k)``             6.3e-03 - 8.4e-03
``G/(G-1) * (n-1)/(n-k)``         8e-09 - 1.5e-06   <-- Stata
================================  ==========================

So ``nl``'s cluster VCE is **CR1-shaped**, ``G/(G-1) * (N-1)/(N-K)``, which is
``regress``'s small-sample factor -- and NOT the ``n/(n-1)``/``G/(G-1)`` pair that
``tobit`` and NB1 measured for their ML sandwiches.  Assuming the same factors
because the arithmetic looks alike would have been wrong by 1.3% in every cluster
SE with two clusters and by 0.8% with five.  ``hc2``/``hc3`` use the leverage of
the Jacobian **alone**, ``h_i = j_i' (J'J)^-1 j_i``: adding an intercept column to
that fit contradicted Stata by 2.7%.

``hc2``/``hc3`` and ``robust`` also differ in how they treat ``e(df_m)`` and the
degrees of freedom, which is reproduced here rather than assumed.  Stata
re-derives ``e(rank)`` from the auxiliary VCE regression (``nl.ado:936-937``), and
under clustering that rank is ``min(k, G-1)`` -- the rank of the cluster meat, not
the number of parameters.  Verified on ``G = 2..20`` with ``k = 2`` and ``k = 3``:
``e(rank) = min(k, G-1)``, ``e(df_m) = rank - const``, ``e(df_t) = G``,
``e(df_r) = G-1``, ``e(rmse) = sqrt(rss/(n-rank))``,
``e(r2_a) = 1 - (1-r2) * G/(G-1)``, and the printed ``P>|t|`` uses ``G-1``
degrees of freedom (checked by inverting the printed p-value: at ``G = 2`` the
t statistic 5.142 has p = .1223 against ``t(1)``, not ``t(72)``).

``e(vce)``/``e(vcetype)`` are posted as Stata spells them, measured term by term:

====================  ==========  ================
``cov_type``          ``e(vce)``  ``e(vcetype)``
====================  ==========  ================
``nonrobust``         ``gnr``     ``""``
``robust``            ``robust``  ``Robust``
``hc2``               ``hc2``     ``Robust HC2``
``hc3``               ``hc3``     ``Robust HC3``
``cluster``           ``cluster`` ``Robust``
====================  ==========  ================

The default is ``gnr``, not ``oim``: ``nl.ado:240`` reads
``local vce2 = cond("`r(vce)'" != "", "`r(vce)'", "gnr")``, and a live
``nl (price = {b0}*exp({b1}*mpg))`` stores ``e(vce) = "gnr"`` with an empty
``e(vcetype)`` -- which is also why the non-robust ``nl`` table prints no banner
row.  ``hc0``, ``hc1``, ``ols`` and ``oim`` are **refused** because Stata's ``nl``
refuses them: ``vce(hc0)`` returns ``vcetype hc0 not allowed``.

Estimator options
-----------------
``distribution="halfnormal"`` (or ``"half-normal"``) is the only implemented
frontier; anything else raises :class:`~westata.errors.UnsupportedError`, because
the truncated and exponential variants need different likelihoods rather than a
flag.  ``frontier``'s ``cov_type`` accepts only ``"nonrobust"``: ``frontier.sthlp``
documents ``vce(oim)``, ``vce(robust)`` and ``vce(cluster)``, but only the
observed information is implemented, and the refusal names the supported value.

Convergence
-----------
``strict=True`` -- the default -- raises
:class:`~westata.errors.ConvergenceError` when the optimiser does not converge;
``strict=False`` downgrades that to a ``RuntimeWarning`` and returns the last
iterate.  A non-converged nonlinear least-squares fit is not an estimate, which
is why returning one behind a warning was the wrong default.  scipy's BFGS
frequently reports "precision loss" at a point whose gradient is already ~1e-6,
so a non-successful BFGS run is polished with Nelder-Mead and the fit is recorded
as converged when the gradient of the objective is below ``1e-4``.  That is
deliberate: forwarding scipy's status verbatim would report failure on the exact
optimum of the fixtures above.

The scalar BFGS fallback differentiates the *analytic* gradient
(:func:`frontier_gradient`) rather than the log-likelihood itself: the
half-normal likelihood is nearly flat along ``sigma_u -> 0``, so a second
difference of the objective loses about half its digits there.  Measured on a
500-observation sample with real inefficiency, the SEs agree with Stata to
``1.7e-07`` on the fixture DGP and the objective Hessian diverged to ``NaN`` at
step ``1e-6``.
"""

from __future__ import annotations

import ast
import math
import warnings
from typing import Any, Callable, Mapping, Sequence

import numpy as np
import pandas as pd
from scipy import optimize, stats
from scipy.linalg import solve_triangular

from westata.estimators._normal_tail import inverse_mills, mills_curvature
from westata.errors import ConsistencyError, ConvergenceError, UnsupportedError
from westata.formula.factor import build_design
from westata.results.base import StataResults
from westata.estimators.least_squares import numerical_hessian

__all__ = ["Frontier", "Nl", "compile_expression", "frontier_loglike"]

#: Gradient infinity-norm below which a polished fit counts as converged.
_GRADIENT_TOLERANCE = 1e-4

#: Relative step of the central differences used for the Jacobian/Hessian.
_DIFFERENCE_STEP = 1e-6

#: Relative step of the central differences used for the Gauss-Newton Jacobian.
#: The covariance is the *inverse* of ``J'J``, so a residual error in ``J`` is
#: amplified by the condition number of the cross-product; a coarser step keeps
#: the truncation error (which is ``O(step^2)``) below the rounding error.
#: Measured on ``nl (mpg = {b0} + {b1}*weight + {b2}*weight^2)``: the standard
#: errors reproduce Stata to 1.4e-12 with 1e-5 against 7.1e-11 with 1e-6.
_JACOBIAN_STEP = 1e-5

#: Candidate multipliers used by the starting-value search (see
#: :meth:`Nl._starting_values`).  Multiplicative, because ``nl`` parameters are
#: scale parameters as often as they are slopes: ``{b0}*exp({b1}*x)`` needs
#: ``b0`` near ``2e4`` on ``auto.dta``, which no additive ladder reaches.
_START_LADDER = (1e-3, 1e-2, 1e-1, 1.0, 1e1, 1e2, 1e3, 1e4)

#: Hard cap on the number of grid points the starting-value search evaluates.
_START_GRID_LIMIT = 4096

#: Larger relative step for the second derivatives (cancellation is worse there).
_HESSIAN_STEP = 1e-5

#: Safety factor on the rank test's differencing-noise floor.
#: A singular value has to clear ``_RANK_NOISE_FACTOR`` times the estimated noise
#: to count as a real direction -- i.e. the decision sits a full decade away from
#: the boundary instead of on it.  See ``_gauss_newton_covariance`` for the
#: measurement: the thinnest true-collinearity margin was 0.46x the raw floor
#: (only a factor 2.2 from flipping), while legitimate models clear the floor by
#: 7-10 orders of magnitude.
_RANK_NOISE_FACTOR = 10.0

# ---------------------------------------------------------------------------
# The expression language
# ---------------------------------------------------------------------------

#: Stata's ``nl`` expression functions.  ``ln`` is Stata's natural logarithm and
#: ``log`` is accepted as its documented alias; ``normal``/``normalden`` are
#: ``Phi``/``phi``.  Every entry is vectorised over a NumPy array.
_FUNCTIONS: dict[str, Callable[[Any], Any]] = {
    "exp": np.exp,
    "ln": np.log,
    "log": np.log,
    "log10": np.log10,
    "sqrt": np.sqrt,
    "abs": np.abs,
    "sin": np.sin,
    "cos": np.cos,
    "tan": np.tan,
    "atan": np.arctan,
    "logit": lambda value: np.log(value / (1.0 - value)),
    "invlogit": lambda value: 1.0 / (1.0 + np.exp(-value)),
    "normal": lambda value: stats.norm.cdf(value),
    "normalden": lambda value: stats.norm.pdf(value),
}

_ALLOWED_FUNCTION_TEXT = ", ".join(sorted(_FUNCTIONS))


def _reject(node: ast.AST) -> ValueError:
    """Build the :class:`ValueError` for one node outside the whitelist."""

    kind = type(node).__name__
    if isinstance(node, ast.Attribute):
        detail = "attribute access is not allowed"
    elif isinstance(node, ast.Subscript):
        detail = "subscripts are not allowed"
    elif isinstance(node, (ast.Lambda, ast.ListComp, ast.SetComp, ast.DictComp,
                           ast.GeneratorExp)):
        detail = "lambdas and comprehensions are not allowed"
    elif isinstance(node, ast.Call):
        function = getattr(node.func, "id", None)
        if function is not None:
            return ValueError(
                f"nl: unknown function {function!r}; the only functions allowed are "
                f"{_ALLOWED_FUNCTION_TEXT}"
            )
        detail = f"only these functions are allowed: {_ALLOWED_FUNCTION_TEXT}"
    elif isinstance(node, (ast.Import, ast.ImportFrom)):
        detail = "imports are not allowed"
    else:
        detail = (
            "only parameters ({name}), data columns, numeric constants, "
            "parentheses, + - * / ** and the functions "
            f"{_ALLOWED_FUNCTION_TEXT} are permitted"
        )
    return ValueError(f"nl: {kind} is not allowed in the expression; {detail}")


def _parse(
    expression: str,
    parameter_names: Sequence[str],
    variable_names: Sequence[str],
) -> tuple[Callable[[Mapping[str, float], pd.DataFrame], np.ndarray], bool]:
    """Validate ``expression`` and return a callable plus its constant flag.

    The returned callable takes the parameter mapping and the data frame and
    returns a length-``n`` prediction.  The flag is ``True`` when the expression
    contains a bare additive parameter, which is how Stata decides that the model
    has a constant term (and therefore whether the total sum of squares is
    centred).

    Raises
    ------
    ValueError
        For any construct outside the whitelist.  Nothing is compiled or
        evaluated, so a hostile formula fails validation instead of running.
    """

    if not isinstance(expression, str):
        raise TypeError(
            f"nl: the expression must be a string, got {type(expression).__name__}"
        )
    text = expression.strip()
    if not text:
        raise ValueError("nl: the right-hand side of the formula is empty")
    try:
        tree = ast.parse(text, mode="eval")
    except SyntaxError as exc:
        raise ValueError(f"nl: cannot parse {text!r}: {exc.msg}") from None

    parameters = list(parameter_names)
    variables = list(variable_names)
    allowed_names = set(parameters) | set(variables)

    # ---- structural validation (recursive, so the message names the culprit)
    def validate(node: ast.AST) -> None:
        if isinstance(node, ast.Constant):
            if isinstance(node.value, bool) or not isinstance(node.value, (int, float)):
                raise ValueError(
                    "nl: only numeric constants are allowed, got "
                    f"{node.value!r}"
                )
            return
        if isinstance(node, ast.Name):
            if node.id not in allowed_names:
                raise ValueError(
                    f"nl: {node.id!r} is neither a parameter nor a column; "
                    f"parameters are {parameters} and columns are {variables}"
                )
            return
        if isinstance(node, ast.UnaryOp):
            if not isinstance(node.op, (ast.USub, ast.UAdd)):
                raise _reject(node)
            validate(node.operand)
            return
        if isinstance(node, ast.BinOp):
            if not isinstance(node.op, (ast.Add, ast.Sub, ast.Mult, ast.Div, ast.Pow)):
                raise _reject(node)
            validate(node.left)
            validate(node.right)
            return
        if isinstance(node, ast.Call):
            # A call is legal only on a whitelisted bare function name; that also
            # rules out __import__(...).system(...) and obj.method(...).
            if not isinstance(node.func, ast.Name) or node.func.id not in _FUNCTIONS:
                raise _reject(node)
            if node.keywords:
                raise ValueError("nl: keyword arguments are not allowed")
            if len(node.args) != 1:
                raise ValueError(
                    f"nl: {node.func.id}() takes exactly one argument"
                )
            validate(node.args[0])
            return
        raise _reject(node)

    validate(tree.body)

    # ---- Stata's "does the model contain a constant term?" test
    def additive_terms(node: ast.AST) -> list[ast.AST]:
        if isinstance(node, ast.BinOp) and isinstance(node.op, (ast.Add, ast.Sub)):
            return additive_terms(node.left) + additive_terms(node.right)
        return [node]

    has_constant = False
    for term in additive_terms(tree.body):
        inner = term
        while isinstance(inner, ast.UnaryOp) and isinstance(
            inner.op, (ast.USub, ast.UAdd)
        ):
            inner = inner.operand
        if isinstance(inner, ast.Name) and inner.id in set(parameters):
            has_constant = True
            break

    # ---- interpretation (never compilation)
    def evaluate(node: ast.AST, values: Mapping[str, float], frame: pd.DataFrame) -> Any:
        if isinstance(node, ast.Constant):
            return float(node.value)
        if isinstance(node, ast.Name):
            if node.id in values:
                return values[node.id]
            return frame[node.id].to_numpy(dtype=float)
        if isinstance(node, ast.UnaryOp):
            operand = evaluate(node.operand, values, frame)
            return -operand if isinstance(node.op, ast.USub) else operand
        if isinstance(node, ast.BinOp):
            left = evaluate(node.left, values, frame)
            right = evaluate(node.right, values, frame)
            if isinstance(node.op, ast.Add):
                return left + right
            if isinstance(node.op, ast.Sub):
                return left - right
            if isinstance(node.op, ast.Mult):
                return left * right
            if isinstance(node.op, ast.Div):
                return left / right
            return left**right  # Pow, validated above
        if isinstance(node, ast.Call):
            assert isinstance(node.func, ast.Name)
            return _FUNCTIONS[node.func.id](evaluate(node.args[0], values, frame))
        raise _reject(node)  # unreachable after validation

    def predict(
        values: Mapping[str, float], frame: pd.DataFrame
    ) -> np.ndarray:
        value = np.asarray(evaluate(tree.body, values, frame), dtype=float)
        if value.ndim == 0:
            return np.full(len(frame), float(value))
        if value.size == 1:
            return np.full(len(frame), float(value.reshape(-1)[0]))
        return np.broadcast_to(value, (len(frame),)).astype(float)

    return predict, has_constant


def compile_expression(
    expression: str,
    parameter_names: Sequence[str],
    variable_names: Sequence[str],
    ) -> Callable[[Mapping[str, float], pd.DataFrame], np.ndarray]:
    """Compile a whitelisted ``nl`` expression into a callable (Stata ``nl``).

    The expression is parsed and interpreted, never passed to ``eval``; only
    arithmetic, listed functions and the named parameters/columns are allowed.

    Parameters
    ----------
    expression : str
        The right-hand side with the ``{name}`` placeholders already replaced by
        their parameter names.
    parameter_names : sequence of str
        Symbols the expression may use as parameters.
    variable_names : sequence of str
        Data columns it may read.

    Returns
    -------
    callable
        ``f(values, frame) -> ndarray`` of length ``len(frame)``.

    Raises
    ------
    ValueError
        For any construct outside the whitelist.

    Notes
    -----
    Mirrors Stata's ``nl`` expression evaluation (``[R] nl``). The expression
    is interpreted, never handed to ``eval``; disallowed constructs fail at
    compile time (no Stata numerical output is implied by this helper).

    Examples
    --------
    Pseudocode (not executed)::

        predict = compile_expression("{b0} * exp(-{b1} * x)", ["b0", "b1"], ["x"])
        yhat = predict({"b0": 4.0, "b1": 0.8}, frame)  # Stata: nl (y = {b0}*exp(-{b1}*x))
    """

    predict, _ = _parse(expression, parameter_names, variable_names)
    return predict


def _gauss_newton_covariance(
    jacobian: np.ndarray,
    sigma2: float,
    parameter_names: Sequence[str],
    *,
    prediction_scale: float = 1.0,
) -> np.ndarray:
    """``s^2 (J'J)^-1``, via a column-normalised QR with an explicit rank test.

    This is the ``vce(gnr)`` estimator (Stata's default for ``nl``).  The bread
    ``(J'J)^-1`` -- and every measurement that forced its construction -- lives in
    :func:`_gauss_newton_bread`, which the sandwich estimators share so that
    ``robust`` differs from ``nonrobust`` only by the meat and never by a second,
    subtly different inverse.

    Raises
    ------
    ConsistencyError
        When ``J_n`` is rank deficient: the model does not identify every
        parameter, and reporting *some* standard error for an unidentified
        direction is worse than refusing.  The message names the collinear
        columns (from the null space of ``J_n``), so a caller can act on it.
    """

    jacobian = np.asarray(jacobian, dtype=float)
    if jacobian.ndim != 2:  # pragma: no cover - callers pass a 2-D Jacobian
        raise ValueError("jacobian must be two-dimensional")
    if jacobian.shape[1] == 0:
        return np.zeros((0, 0), dtype=float)
    # The bread (rank test, column normalisation, QR solve) is shared with the
    # sandwich estimators; the non-robust VCE is that bread times s^2.  Keeping it
    # in one place is what makes ``robust`` differ from ``nonrobust`` only by the
    # meat, never by a second, subtly different inverse.
    covariance = float(sigma2) * _gauss_newton_bread(
        jacobian, parameter_names, prediction_scale=prediction_scale
    )
    return np.asarray(covariance, dtype=float)


def _gauss_newton_bread(
    jacobian: np.ndarray,
    parameter_names: Sequence[str],
    *,
    prediction_scale: float = 1.0,
) -> np.ndarray:
    """``(J'J)^-1`` via a column-normalised QR with an explicit rank test.

    Every VCE in this module is built on this single bread, so the measurements
    below decide all of them at once.

    Three decisions, each forced by measurement on
    ``nl (mpg = {b0} + {b1}*weight + {b2}*weight^2)`` (``auto.dta``):

    1. **Never form ``J'J``.**  Squaring the design doubles the condition
       number: ``cond(J) = 1.6e8`` here, so ``cond(J'J) = 2.6e16`` and the
       smallest eigenvalue of the cross-product (``3.4e-1`` against
       ``8.7e15``) sits **below** numpy's default ``pinv`` cut-off
       (``max(shape) * eps = 6.7e-16`` relative).  ``np.linalg.pinv`` then
       silently zeroes that direction, which is how the standard error of
       ``/b0`` came out as ``3.95e-07`` where Stata reports ``5.77``, with every
       point estimate still exact.  Solving with ``R`` from ``qr(J)`` keeps the
       problem at ``cond(J)``: the SEs then reproduce Stata to ``1.4e-12``.
    2. **Test the rank of ``J``, not of ``J'J``.**  A rank test on the
       cross-product would reject this perfectly estimable model (it reports
       ``rank = 2`` of 3).  The rank of ``J`` is what decides identification.
    3. **Test it in the column-normalised space.**  With ``D = diag(||J[:,k]||)``
       and ``J_n = J D^-1``, rank is decided from ``svd(J_n)``.  ``J`` mixes
       parameters with wildly different units -- ``weight^2`` is ``1e8`` times the
       constant -- so a threshold on the raw singular values of ``J`` is a
       statement about the caller's units, not about identification.  Measured:
       rescaling ``u`` by ``1e3`` in ``{b0} + {b1}*u + {b2}*u^2`` leaves
       ``cond(J_n) = 65.26`` bit-for-bit unchanged while the raw
       ``s_min/s_max`` moves from ``6.25e-09`` to ``4.97e-03``, and the raw test
       REFUSED the rescaled model while accepting the original -- the same
       identifiable model, two different answers.  The normalised test accepts
       all five scalings and still refuses an exactly collinear pair.

    The tolerance on ``J_n`` is ``max(shape) * eps / h`` (``h`` the relative
    differencing step, default :data:`_JACOBIAN_STEP`): ``J`` is a central
    difference, so its entries carry a rounding error of about ``eps * |f| / h``,
    and a test below that noise floor would call an exactly collinear design full
    rank.  Because ``J_n``'s columns are unit-norm this is a *dimensionless*
    number -- it does not move when the caller changes units.

    The inverse follows from ``J'J = D J_n' J_n D``, so
    ``(J'J)^-1 = D^-1 (J_n'J_n)^-1 D^-1``; ``(J_n'J_n)^-1`` comes from ``J_n``'s QR
    factor and ``D^-1`` is applied on both sides.  Normalising here does **not**
    change the reported standard errors: it is an exact algebraic rearrangement of
    the same inverse, plus a rank test that is no longer unit-dependent.

    Raises
    ------
    ConsistencyError
        When ``J_n`` is rank deficient: the model does not identify every
        parameter, and reporting *some* standard error for an unidentified
        direction is worse than refusing.  The message names the collinear
        columns (from the null space of ``J_n``), so a caller can act on it.
    """

    jacobian = np.asarray(jacobian, dtype=float)
    n, k = jacobian.shape
    if k == 0:
        return np.zeros((0, 0), dtype=float)
    if not np.all(np.isfinite(jacobian)):
        raise ConsistencyError(
            "nl: the Jacobian of the prediction is not finite; the parameters are "
            "likely not identified at this point"
        )

    # D = diag(||J[:,k]||); a parameter whose column is identically zero carries no
    # information at all and is handled by the rank test below (norm -> 1 keeps
    # the normalisation defined so the message can still list it).
    norms = np.linalg.norm(jacobian, axis=0)
    zero_columns = [
        name for name, norm in zip(parameter_names, norms) if norm == 0.0
    ]
    safe_norms = np.where(norms > 0.0, norms, 1.0)
    normalised = jacobian / safe_norms

    _, singular, right = np.linalg.svd(normalised, full_matrices=False)

    # ---- noise floor of the *normalised* matrix
    # Every column of J is a central difference, so its absolute error is about
    # ``eps * ||f|| / h`` -- the same for all columns, independent of the
    # parameter's scale.  Normalising by ||J[:,k]|| divides that constant by the
    # column norm, so a column with a small norm (a regressor entered at 1e-6
    # scale) arrives with a *large relative* error.  Measured: with
    # ``z = x*1e-6`` the absolute error is 8.8e-10 but ||col_b|| = 2.7e-5, so the
    # normalised column is only good to 3.3e-5 -- which is why a single fixed
    # tolerance cannot work and the exactly collinear direction looked like a
    # singular value of 8e-6.
    magnitude = max(float(prediction_scale), 1.0)
    column_noise = np.finfo(float).eps * magnitude / (_JACOBIAN_STEP * safe_norms)
    # ``||E||_2 <= ||E||_F`` bounds how far the computed J_n can be from a
    # rank-deficient matrix: a singular value inside that band is
    # indistinguishable from zero, so it is treated as zero.
    #
    # The *_RANK_NOISE_FACTOR* margin exists because the decision must not sit on
    # the boundary.  Measured on the exactly collinear triple
    # ``{a}*x + {b}*z + {c}``, the smallest singular value lands at 0.049x the raw
    # noise floor at ``z = x``, 0.46x at ``z = x*1e-6`` and 0.012x at ``z = x*1e6``
    # -- a 0.46x margin is only a factor 2.2 from flipping, and that is thin
    # enough for a different BLAS path or a different summation order to decide
    # differently.  Legitimate models sit 1e7-1e10 times *above* the floor
    # (quadratic 3.3e8, exp-decay 3.0e10, linear 1.1e7), so widening the band by
    # this factor costs nothing in discrimination and removes the knife edge.
    tolerance = _RANK_NOISE_FACTOR * max(
        float(np.linalg.norm(column_noise)),
        np.finfo(float).eps * max(normalised.shape),
    )
    rank = int(np.sum(singular > tolerance))
    if rank < k:
        null_directions = right[rank:]
        culprits: list[str] = []
        for direction in null_directions:
            # The parameters that move together along this null direction: the
            # entries of the right singular vector at the normalised scale.
            worst = int(np.argmax(np.abs(direction)))
            label = parameter_names[worst]
            if label not in culprits:
                culprits.append(label)
        detail = ", ".join(zero_columns) if zero_columns else ", ".join(culprits)
        condition = (
            float(singular[0] / singular[-1]) if singular[-1] > 0.0 else float("inf")
        )
        raise ConsistencyError(
            f"nl: the column-normalised Jacobian has rank {rank} but the model has "
            f"{k} parameters, so at least one parameter is not identified and its "
            f"standard error does not exist. cond(J_n) = {condition:.3e} "
            f"(dimensionless, column-normalised); singular values "
            f"{', '.join(f'{value:.3e}' for value in singular)} against a noise "
            f"floor of {tolerance:.3e}. The offending parameters are {detail}: "
            "they enter the model only through a linear combination of each other "
            "(a duplicate regressor, or a parameter whose column is identically "
            "zero). Rescaling the variables does not fix this -- the test is "
            "scale-free by construction -- so the model itself must change."
        )

    try:
        r_factor = np.linalg.qr(normalised, mode="r")
        inverse = solve_triangular(r_factor, np.eye(k), lower=False)
    except np.linalg.LinAlgError as exc:  # pragma: no cover - guarded by the rank test
        raise ConsistencyError(
            f"nl: the Gauss-Newton cross-product is singular ({exc}); the model is "
            "not identified on these data"
        ) from None
    inner = inverse @ inverse.T
    return np.asarray(inner / safe_norms[:, None] / safe_norms[None, :], dtype=float)


# ---------------------------------------------------------------------------
# nl's variance estimators
# ---------------------------------------------------------------------------

#: ``cov_type`` values ``nl`` accepts, mapped to Stata's ``e(vce)`` spelling.
#: ``hc0``/``hc1``/``ols``/``oim`` are deliberately ABSENT: Stata's own ``nl``
#: rejects them (``vce(hc0)`` -> "vcetype hc0 not allowed", measured), and
#: accepting a spelling Stata cannot produce would make a westata table claim a
#: variance estimator the Stata run it is compared against could never emit.
_NL_COV_TYPES: dict[str, str] = {
    "nonrobust": "gnr",
    "gnr": "gnr",
    "robust": "robust",
    "hc2": "hc2",
    "hc3": "hc3",
    "cluster": "cluster",
    "hac": "hac",
}

#: Stata's ``e(vcetype)`` per ``e(vce)``, measured from ``nl.ado:1103-1124`` and a
#: live StataNow 19.5.  ``gnr`` -- the default -- leaves it EMPTY, which is why the
#: non-robust ``nl`` table prints no banner row above the column headers.
_NL_VCETYPE: dict[str, str] = {
    "gnr": "",
    "robust": "Robust",
    "hc2": "Robust HC2",
    "hc3": "Robust HC3",
    "cluster": "Robust",
    "hac": "HAC",
}

_NL_SUPPORTED_TEXT = "'nonrobust', 'robust', 'hc2', 'hc3', 'hac' or 'cluster'"

#: This package's own ``cov_type`` label per ``e(vce)``.  Separate from
#: ``_NL_COV_TYPES`` because the two vocabularies are deliberately different: the
#: RESULT echoes the package's canonical name (``"nonrobust"``, matching ``tobit``
#: and the rest of the tree) while ``e(vce)``/``e(vcetype)`` carry Stata's spelling
#: (``"gnr"``).  Collapsing them would either put a token in ``e(vce)`` that Stata
#: never stores or report ``"gnr"`` from ``.cov_type``, which no other estimator
#: does.
_NL_COV_TYPE_LABEL: dict[str, str] = {
    "gnr": "nonrobust",
    "robust": "robust",
    "hc2": "hc2",
    "hc3": "hc3",
    "cluster": "cluster",
    "hac": "hac",
}


def _normalize_nl_cov_type(cov_type: Any) -> str:
    """Map ``cov_type`` onto ``e(vce)``, or explain what ``nl`` does support."""

    requested = "nonrobust" if cov_type is None else str(cov_type).strip()
    if not requested:
        requested = "nonrobust"
    token = _NL_COV_TYPES.get(requested.lower())
    if token is None:
        raise ValueError(
            f"nl: cov_type must be {_NL_SUPPORTED_TEXT}; got {cov_type!r}. "
            "Stata's nl documents vce(gnr), vce(robust), vce(hc2), vce(hc3), "
            "vce(hac) and vce(cluster clustvar) -- 'nonrobust' is this package's "
            "name for Stata's default gnr. vce(hac) is not implemented, and "
            "vce(hc0)/vce(hc1) do not exist for nl in Stata either."
        )
    return token


def _cluster_groups_from_kwds(
    cov_kwds: Mapping[str, Any] | None,
    observations: int,
    command: str,
) -> np.ndarray:
    """Pull the cluster id out of ``cov_kwds``, checking it lines up with the data."""

    groups = dict(cov_kwds or {}).get("groups")
    if groups is None:
        raise ConsistencyError(
            f"{command}: cov_type='cluster' needs the cluster id; pass "
            "cov_kwds={'groups': <array or Series of length n>}, as in "
            "fit(cov_type='cluster', cov_kwds={'groups': frame['state']})"
        )
    values = np.asarray(groups).reshape(-1)
    if values.size == 0:
        raise ConsistencyError(
            f"{command}: cov_kwds['groups'] is empty; it must hold one cluster id "
            f"per observation ({observations} values)"
        )
    if values.size != observations:
        raise ConsistencyError(
            f"{command}: cov_kwds['groups'] has {values.size} entries but the "
            f"model has {observations} observations; the cluster ids must line up "
            "row for row with the estimation sample"
        )
    return values


def _nl_sandwich(bread: np.ndarray, meat: np.ndarray, factor: float) -> np.ndarray:
    """``factor * bread @ meat @ bread``, symmetrised, via the shared helper.

    Named ``_nl_*`` rather than ``_sandwich`` on purpose: ``discrete.py`` and
    ``postestimation/suest.py`` each own one, so a third definition under the same
    private name would be exactly the R6.1 "same name, three behaviours" hazard --
    and the convention checker fails the tree for it.  The arithmetic is shared, so
    every family symmetrises identically.
    """

    from westata.estimators.discrete import _sandwich as _shared_sandwich

    return _shared_sandwich(bread, meat, factor)


def _nl_cluster_meat(
    scores: np.ndarray, groups: np.ndarray
) -> tuple[np.ndarray, int]:
    """``sum_g (sum_{i in g} s_i)(sum_{i in g} s_i)'`` together with ``G``.

    Delegates to :func:`westata.estimators.discrete._cluster_meat` for the same
    reason as :func:`_nl_sandwich`: the grouping arithmetic must not exist twice,
    and the group COUNT has to come from the same place as the meat.
    """

    from westata.estimators.discrete import _cluster_meat as _shared_cluster_meat

    return _shared_cluster_meat(scores, groups)


def _nl_robust_covariance(
    jacobian: np.ndarray,
    residual: np.ndarray,
    parameter_names: Sequence[str],
    *,
    cov_type: str,
    groups: np.ndarray | None,
    prediction_scale: float = 1.0,
    hac_lags: int = 0,
) -> tuple[np.ndarray, int | None]:
    """Stata's ``vce(robust)``/``hc2``/``hc3``/``cluster`` for ``nl``.

    Returns the covariance and the cluster count (``None`` when not clustered).

    All four are the same sandwich around the shared Gauss-Newton bread.  With
    ``j_i`` row ``i`` of ``J``, ``u_i`` the residual and
    ``h_i = j_i' (J'J)^-1 j_i`` the leverage of the GAUSS-NEWTON design:

        robust   V = bread [sum_i u_i^2 j_i j_i']          bread * n/(n-k)
        hc2      V = bread [sum_i u_i^2/(1-h_i) j_i j_i']  bread
        hc3      V = bread [sum_i u_i^2/(1-h_i)^2 j_i j_i'] bread
        cluster  V = bread [sum_g S_g S_g']                bread * G/(G-1)*(n-1)/(n-k)

    Every factor above is MEASURED, not assumed -- see the module docstring for
    the method (rebuild the raw sandwich at Stata's own ``e(b)``, then solve for
    the scalar each printed SE implies) and for the rejected candidates.  Two
    details are easy to get wrong and both were caught by measurement:

    * ``hc2``/``hc3`` carry **no** additional small-sample scalar (the implied one
      came out ``1.000000094``), and their leverage is computed from ``J`` alone.
      Recomputing ``h`` on ``[J, 1]`` -- i.e. as if the auxiliary regression had a
      constant -- contradicted Stata by 2.7%.
    * ``cluster`` is CR1-shaped, ``G/(G-1) * (N-1)/(N-K)``, NOT the
      ``n/(n-1)``/``G/(G-1)`` pair that ``tobit`` and NB1 measured for their ML
      sandwiches.  On the ``G=2`` sample ``G/(G-1)`` alone is 1.3% low in every
      SE, and ``G/(G-1)*n/(n-1)`` is 0.033% low; only the CR1 form reproduces all
      of them (5e-06, and 8e-09..1.5e-06 across ``G = 2..20``).
    """

    jacobian = np.asarray(jacobian, dtype=float)
    residual = np.asarray(residual, dtype=float).reshape(-1)
    observations, parameters = jacobian.shape
    bread = _gauss_newton_bread(
        jacobian, parameter_names, prediction_scale=prediction_scale
    )
    # The score contribution of each observation for a least-squares objective.
    scores = residual[:, None] * jacobian

    kind = str(cov_type).strip().lower()
    if kind == "robust":
        # MEASURED: n/(n-k), the textbook HC1 factor -- and NOT the n/(n-1) that
        # tobit/NB1 needed. Implied scalars on auto.dta: 1.02777787 and
        # 1.02777785 against 74/72 = 1.027777778.
        return _nl_sandwich(
            bread,
            scores.T @ scores,
            observations / (observations - parameters),
        ), None

    if kind == "hac":
        # NEWEY-WEST HAC. MEASURED (round 67, 200 rows, nl on sqrt(x1)): the coefficient does not move under vce(hac) --
        # only the standard error -- and the lag length is a free parameter:
        #     default (gnr)          se(b1) .26291369
        #     vce(hac nwest 4)       se(b1) .25769099
        #     vce(hac nwest 8)       se(b1) .25182787
        # The Bartlett kernel with weight 1 - l/(L+1) is what `nwest #` selects in Stata.
        lags = int(hac_lags)
        if lags < 0:
            raise ValueError(f"nl: vce(hac) needs a non-negative lag length; got {lags}")
        meat = scores.T @ scores
        for lag in range(1, lags + 1):
            weight = 1.0 - lag / (lags + 1.0)
            if lag >= scores.shape[0]:
                break
            gamma = scores[lag:].T @ scores[:-lag]
            meat = meat + weight * (gamma + gamma.T)
        # MEASURED SCALAR: n/(n-k). The two standard errors implied ratios of 1.00758523 and 1.00758522 against Stata's
        # own numbers, and sqrt(n/(n-k)) with n=200, k=3 is 1.00758544 -- seven digits, so the scaling is certain.
        # Unlike hc2/hc3, which needed no scalar, HAC carries this one.
        return _nl_sandwich(bread, meat, observations / (observations - parameters)), None

    if kind in ("hc2", "hc3"):
        # MEASURED: implied scalar 1.000000094 -> no scalar, and the leverage is
        # the Jacobian's own h_i = j_i'(J'J)^-1 j_i.
        leverage = np.einsum("ij,jk,ik->i", jacobian, bread, jacobian)
        # h_i >= 1 makes the weight infinite. That only happens for a saturated
        # observation; refusing is better than emitting inf/nan SEs.
        if np.any(leverage >= 1.0):
            raise ConsistencyError(
                f"nl: vce({kind}) needs 1 - h_i > 0 for every observation, but the "
                f"Gauss-Newton leverage reaches {float(np.max(leverage)):.6g}. An "
                "observation with h_i >= 1 is fitted exactly and the HC"
                f"{'2' if kind == 'hc2' else '3'} weight is undefined; drop it or "
                "use vce(robust)."
            )
        power = 1.0 if kind == "hc2" else 2.0
        weights = residual**2 / (1.0 - leverage) ** power
        meat = (jacobian * weights[:, None]).T @ jacobian
        return _nl_sandwich(bread, meat, 1.0), None

    if kind != "cluster":  # pragma: no cover - callers validate first
        raise ValueError(f"nl: unsupported cov_type {cov_type!r}")

    if groups is None:  # pragma: no cover - callers validate first
        raise ConsistencyError(
            "nl: cov_type='cluster' needs cov_kwds={'groups': ...}"
        )
    meat, n_groups = _nl_cluster_meat(scores, groups)
    if n_groups < 2:
        raise ConsistencyError(
            "nl: cov_type='cluster' needs at least two clusters; the grouping "
            f"variable has {n_groups}. A single cluster cannot estimate a "
            "between-cluster variance -- use vce(robust) instead."
        )
    # MEASURED: CR1, G/(G-1)*(N-1)/(N-K). See the docstring for the sweep that
    # separates this from G/(G-1) alone and from G/(G-1)*n/(n-1).
    factor = (n_groups / (n_groups - 1.0)) * (
        (observations - 1.0) / (observations - parameters)
    )
    return _nl_sandwich(bread, meat, factor), n_groups


def _warn_or_raise(converged: bool, message: str, strict: bool) -> None:
    """Shared ``strict=`` handling for both estimators."""

    if converged:
        return
    if strict:
        raise ConvergenceError(message)
    warnings.warn(message, RuntimeWarning, stacklevel=3)


def _gradient_infinity_norm(objective: Callable[[np.ndarray], float],
                            point: np.ndarray) -> float:
    """Central-difference gradient's infinity norm, for convergence reporting."""

    gradient = np.zeros(point.size, dtype=float)
    for position in range(point.size):
        step = _DIFFERENCE_STEP * max(1.0, abs(point[position]))
        forward = point.copy()
        backward = point.copy()
        forward[position] += step
        backward[position] -= step
        gradient[position] = (
            objective(forward) - objective(backward)
        ) / (2.0 * step)
    return float(np.max(np.abs(gradient))) if gradient.size else 0.0


def _nl_gauss_newton(residuals, point, maxiter):
    """Gauss-Newton search with step halving and expansion."""
    size = point.size
    epsilon = np.cbrt(np.finfo(float).eps)
    small_change = False
    for iteration in range(maxiter + 1):
        residual = residuals(point)
        rss = residual @ residual
        if not np.isfinite(rss):
            return None
        jac = np.empty((residual.size, size))
        for j, step in enumerate(epsilon * (np.abs(point) + epsilon)):
            delta = np.zeros_like(point)
            delta[j] = step
            jac[:, j] = (residuals(point - delta) - residuals(point + delta)) / (2 * step)
        if not np.isfinite(jac).all():
            return None
        # Multiplicative models can have zero slope derivatives until
        # their amplitude has been estimated on the first iteration.
        direction, _, rank, _ = np.linalg.lstsq(jac, residual, rcond=None)
        projected = jac @ direction
        if small_change and projected @ projected <= 1e-5:
            return (point, jac) if rank == size else None
        if not rank or iteration == maxiter:
            return None

        def value(candidate):
            trial = residuals(candidate)
            return trial @ trial

        for halvings in range(20):
            updated = point + direction
            objective = value(updated)
            if objective <= rss:
                break
            direction *= 0.5
        else:
            return None
        if not halvings and objective < rss:
            increment = direction / 8
            for _ in range(8):
                trial = value(updated + increment)
                if not trial < objective:
                    break
                updated, objective = updated + increment, trial
                increment *= 2
        small_change = (
            abs(rss - objective) <= 1e-7 * (1 + rss)
            or np.max(np.abs(updated - point) / (1 + np.abs(point))) <= 1e-6
        )
        point = updated
    return None


def _jacobian(
    predict: Callable[[np.ndarray], np.ndarray], point: np.ndarray
) -> np.ndarray:
    """Central-difference Jacobian of ``predict`` at ``point``.

    The optimiser and covariance calculation share :data:`_JACOBIAN_STEP`. The
    covariance inverts ``J'J``, so the step has to be chosen for the *inverse*
    problem (see the constant's own comment).

    The caller passes the response's magnitude to
    :func:`_gauss_newton_covariance` separately because the rank test needs it: a
    central difference is accurate to about ``eps * ||f|| / h``, and that absolute
    error becomes a *relative* error of ``eps * ||f|| / (h * ||J[:,k]||)`` for a
    column of norm ``||J[:,k]||``.  Without the magnitude the caller cannot tell
    whether a small singular value is a real deficiency or differencing noise.
    """

    base = np.asarray(predict(point), dtype=float)
    jacobian = np.empty((base.size, point.size), dtype=float)
    for position in range(point.size):
        step = _JACOBIAN_STEP * max(1.0, abs(point[position]))
        forward = point.copy()
        backward = point.copy()
        forward[position] += step
        backward[position] -= step
        jacobian[:, position] = (
            np.asarray(predict(forward), dtype=float)
            - np.asarray(predict(backward), dtype=float)
        ) / (2.0 * step)
    return jacobian


def _numerical_hessian(
    objective: Callable[[np.ndarray], float],
    point: np.ndarray,
    *,
    gradient: Callable[[np.ndarray], np.ndarray] | None = None,
    step: float | None = None,
) -> np.ndarray:
    """Delegate to the shared rule (R6.1).

    This module supplies the one capability the other two copies lacked --
    differentiating a closed-form gradient -- so the shared implementation
    carries it (``least_squares.numerical_hessian``).
    """

    return numerical_hessian(objective, point, gradient=gradient, step=step)


def frontier_loglike(
    theta: np.ndarray,
    y: np.ndarray,
    exog: np.ndarray,
    *,
    cost: bool = False,
    ) -> float:
    """Normal/half-normal stochastic-frontier log-likelihood (Stata ``frontier``).

    This is the likelihood :meth:`Frontier.fit` maximises for the default
    half-normal inefficiency distribution.

    Parameters
    ----------
    theta : numpy.ndarray
        ``[beta, lnsig2v, lnsig2u]`` -- the parameter vector in the order the
        fitted result reports it.
    y : numpy.ndarray
        Dependent variable, length ``n``.
    exog : numpy.ndarray
        Design matrix ``n x k``.
    cost : bool, default=False
        Flip the residual sign for a cost frontier (Stata ``frontier, cost``).

    Returns
    -------
    float
        ``sum_i [ln 2 - ln sigma + ln phi(e_i/sigma) + ln Phi(-e_i lambda/sigma)]``
        with ``e = y - x'b``, ``sigma^2 = exp(lnsig2v) + exp(lnsig2u)`` and
        ``lambda = sqrt(exp(lnsig2u - lnsig2v))``.

    See Also
    --------
    Frontier : Estimator maximising this likelihood.

    Notes
    -----
    Mirrors Stata's ``frontier`` half-normal likelihood (``fron_hn.ado``,
    ``frontier.sthlp``). The tail uses ``norm.logcdf`` for stability: at
    ``z = -40`` it is about ``-804`` where ``ln(norm.cdf(z))`` would be ``-inf``.
    The public exposure lets the likelihood be checked against an independent
    implementation; no specific Stata-match claim is made here.

    Examples
    --------
    Pseudocode (not executed)::

        ll = frontier_loglike(theta, y, X)  # Stata: frontier y x1 x2
    """

    beta = np.asarray(theta, dtype=float)[: exog.shape[1]]
    lnsig2v = float(theta[exog.shape[1]])
    lnsig2u = float(theta[exog.shape[1] + 1])
    sigma2 = math.exp(lnsig2v) + math.exp(lnsig2u)
    sigma = math.sqrt(sigma2)
    lam = math.exp(0.5 * (lnsig2u - lnsig2v))
    sign = -1.0 if cost else 1.0
    z = sign * (np.asarray(y, dtype=float) - exog @ beta) / sigma
    log_density = -0.5 * z**2 - 0.5 * math.log(2.0 * math.pi)
    tail = stats.norm.logcdf(-z * lam)
    total = float(
        np.sum(math.log(2.0) - math.log(sigma) + log_density + tail)
    )
    return total


#: ``fron_tn2.ado:31`` -- the bound on ``|ln(sigma_s^2)|`` for the conditional-mean variant.
_CM_LN_SIGS2_BOUND = 20.0


def frontier_conditional_mean_loglike(
    theta: np.ndarray,
    y: np.ndarray,
    exog: np.ndarray,
    cm: np.ndarray,
    *,
    cost: bool = False,
) -> float:
    """Truncated-normal frontier with a CONDITIONAL MEAN, transcribed from ``fron_tn2.ado:46-52``.

    ``theta = [beta, gamma, ivl_gamma, ln_sigs2]`` where ``gamma`` is the ``mu`` equation's coefficient block of
    length ``cm.shape[1]``. Everything else is the ``fron_tn2`` likelihood with ``mu`` promoted from a scalar to
    ``mu_i = cm_i @ gamma`` -- what ``frontier.ado``'s model statement does when ``cm()`` is given.

    MEASURED on StataNow 19.5 (600 rows, sigma_u .6 / sigma_v .3) at Stata's own estimates of
    ``frontier y x, distribution(tnormal) cm(z)``: returns -382.80537 against Stata's e(ll) -382.80537.
    """

    n_exog = exog.shape[1]
    n_cm = cm.shape[1]

    vector = np.asarray(theta, dtype=float)
    beta = vector[:n_exog]
    gamma_block = vector[n_exog: n_exog + n_cm]
    ivl_gamma = float(vector[n_exog + n_cm])
    ln_sigs2 = float(vector[n_exog + n_cm + 1])

    if abs(ln_sigs2) > _CM_LN_SIGS2_BOUND:
        ln_sigs2 = math.copysign(_CM_LN_SIGS2_BOUND, ln_sigs2)

    sign = 1.0 if not cost else -1.0
    sigma_s = math.exp(0.5 * ln_sigs2)
    sigs2 = sigma_s * sigma_s
    frac = math.exp(ivl_gamma) / (1.0 + math.exp(ivl_gamma))
    sigma_u = math.sqrt(frac * sigs2)
    sigma_v = math.sqrt((1.0 - frac) * sigs2)
    lam = sigma_u / sigma_v

    mu = cm @ gamma_block
    residual = np.asarray(y, dtype=float) - exog @ beta
    z1 = mu / sigma_u
    z2 = (mu / lam - sign * lam * residual) / sigma_s
    z3 = (residual + sign * mu) / sigma_s

    total = (
        -0.5 * math.log(2.0 * math.pi)
        - math.log(sigma_s)
        - stats.norm.logcdf(z1)
        + stats.norm.logcdf(z2)
        - 0.5 * z3 * z3
    )
    return float(np.sum(total))



def frontier_heteroskedastic_loglike(
    theta: np.ndarray,
    y: np.ndarray,
    exog: np.ndarray,
    *,
    cost: bool = False,
    uhet: "np.ndarray | None" = None,
    vhet: "np.ndarray | None" = None,
) -> float:
    """Half-normal frontier log-likelihood with heteroskedastic components.

    MEASURED on StataNow 19.5 (600 rows, a DGP with REAL inefficiency: sigma_u = 0.6, sigma_v = 0.3), evaluating
    this function at Stata's own estimates:

        frontier y x, uhet(z)   e(ll) -385.56731   ours -385.567306
        frontier y x, vhet(z)   e(ll) -385.67680   ours -385.676795

    STRUCTURE, from `frontier.ado`'s model statement: the two log-variances stop being scalars and become
    EQUATIONS with their own linear predictors. Stata ships no separate ado for this -- there is no
    `fron_hnhet.ado` -- so the likelihood is the half-normal one with per-observation variances:

        sigma2_i = exp(lnsig2v_i) + exp(lnsig2u_i)
        lambda_i = sqrt(exp(lnsig2u_i - lnsig2v_i))
        lnf_i    = ln 2 - ln sigma_i + ln phi(e_i/sigma_i) + ln Phi(-lambda_i e_i/sigma_i)

    THE COLUMN ORDER OF THE TWO DESIGN MATRICES DIFFERS, and getting it wrong is what made the first attempt
    miss by 173 log-likelihood units. Stata prints ``e(b)`` with the COVARIATE before the constant in these
    equations:

        uhet(z)  ->  lnsig2u: z  then  lnsig2u: _cons
        vhet(z)  ->  lnsig2v: z  then  lnsig2v: _cons

    so the caller passes ``uhet`` as ``[z, 1]`` and ``vhet`` as ``[1, z]`` respectively. Both spellings are
    verified above at Stata's estimates, which is the only reason the difference is known.

    WHY A SEPARATE FUNCTION rather than a flag inside `frontier_loglike`: the scalar version reads its two
    variance parameters as scalars in the parameter vector and this one needs vectors. Switching one function
    between a scalar and a matrix block is how indexing errors get in, and the scalar path is already validated
    against Stata -- so the two stay separate and are checked against each other.
    """

    n_exog = exog.shape[1]
    n_v = 1 if vhet is None else vhet.shape[1]
    n_u = 1 if uhet is None else uhet.shape[1]

    vector = np.asarray(theta, dtype=float)
    beta = vector[:n_exog]
    beta_v = vector[n_exog: n_exog + n_v]
    beta_u = vector[n_exog + n_v: n_exog + n_v + n_u]

    size = np.asarray(y).size
    lnsig2v = vhet @ beta_v if vhet is not None else np.full(size, float(beta_v[0]))
    lnsig2u = uhet @ beta_u if uhet is not None else np.full(size, float(beta_u[0]))

    sigma = np.sqrt(np.exp(lnsig2v) + np.exp(lnsig2u))
    lam = np.sqrt(np.exp(lnsig2u - lnsig2v))

    sign = -1.0 if cost else 1.0
    residual = np.asarray(y, dtype=float) - exog @ beta
    z = sign * residual / sigma

    total = (
        math.log(2.0)
        - np.log(sigma)
        - 0.5 * z * z
        - 0.5 * math.log(2.0 * math.pi)
        + stats.norm.logcdf(-z * lam)
    )
    return float(np.sum(total))



def frontier_loglike_obs(
    theta: np.ndarray,
    y: np.ndarray,
    exog: np.ndarray,
    *,
    cost: bool = False,
) -> np.ndarray:
    """Per-observation half-normal frontier log-likelihood, length ``n``.

    ``frontier_loglike`` sums these; exposing the rows separately is what the robust sandwich needs.
    The row form is checked against the total by a test, so it cannot drift from the objective.
    """

    beta = np.asarray(theta, dtype=float)[: exog.shape[1]]
    lnsig2v = float(theta[exog.shape[1]])
    lnsig2u = float(theta[exog.shape[1] + 1])
    sigma2 = math.exp(lnsig2v) + math.exp(lnsig2u)
    sigma = math.sqrt(sigma2)
    lam = math.exp(0.5 * (lnsig2u - lnsig2v))
    sign = -1.0 if cost else 1.0
    z = sign * (np.asarray(y, dtype=float) - exog @ beta) / sigma
    return (
        math.log(2.0)
        - math.log(sigma)
        - 0.5 * math.log(2.0 * math.pi)
        - 0.5 * z**2
        + stats.norm.logcdf(-z * lam)
    )


def frontier_scores(
    theta: np.ndarray,
    y: np.ndarray,
    exog: np.ndarray,
    *,
    cost: bool = False,
) -> np.ndarray:
    """Per-observation score rows, shape ``(n, k+2)``, by central differences of the row form."""

    point = np.asarray(theta, dtype=float)
    scores = np.zeros((y.size, point.size))
    for position in range(point.size):
        step = 1e-6 * max(abs(point[position]), 1e-6)
        up, down = point.copy(), point.copy()
        up[position] += step
        down[position] -= step
        scores[:, position] = (
            frontier_loglike_obs(up, y, exog, cost=cost) - frontier_loglike_obs(down, y, exog, cost=cost)
        ) / (2.0 * step)
    return scores


#: ``fron_tn2.ado:31`` -- the bound on ``|ln(sigma_s^2)|``.
_TNORMAL_LN_SIGS2_BOUND = 20.0


def frontier_tnormal_loglike(
    theta: np.ndarray,
    y: np.ndarray,
    exog: np.ndarray,
    *,
    cost: bool = False,
) -> float:
    """Normal/truncated-normal frontier log-likelihood, transcribed from ``fron_tn2.ado:46-52``.

    ``theta = [beta, mu, ivl_gamma, ln_sigs2]`` in the order ``fron_tn2.ado:26-29`` reads them, which is also
    the order Stata prints: ``x ... /mu /lnsigma2 /lgtgamma``.

    WHY ``fron_tn2`` AND NOT ``fron_tn``. Stata ships a transformed and an untransformed implementation and
    selects between them on an internal flag. They parameterise the location block differently -- ``zd`` against
    ``mu`` -- and only one reproduces what Stata PRINTS. MEASURED at Stata's own estimates on the reference
    fixture (500 rows), against ``e(ll) = -696.78823``:

        fron_tn2, mu plain             -696.788233    matches
        fron_tn with zd = mu           -696.932225    off by -.143995
        fron_tn with zd = mu/sigmaS^2  -696.929710    off by -.141480
        fron_tn with zd = mu/sigmaS    -696.930960    off by -.142730

    so ``/mu`` is the truncated-normal MEAN ITSELF, not a scaled location.
    """

    n_exog = exog.shape[1]
    beta = np.asarray(theta, dtype=float)[:n_exog]
    mu = float(theta[n_exog])
    ivl_gamma = float(theta[n_exog + 1])
    ln_sigs2 = float(theta[n_exog + 2])

    # fron_tn2.ado:32-34 -- the only clamp in this variant; fron_tn additionally floors zd, this one does not.
    if abs(ln_sigs2) > _TNORMAL_LN_SIGS2_BOUND:
        ln_sigs2 = math.copysign(_TNORMAL_LN_SIGS2_BOUND, ln_sigs2)

    sign = 1.0 if not cost else -1.0
    sigma_s = math.exp(0.5 * ln_sigs2)
    sigs2 = sigma_s * sigma_s
    gamma = math.exp(ivl_gamma) / (1.0 + math.exp(ivl_gamma))
    sigma_u = math.sqrt(gamma * sigs2)
    sigma_v = math.sqrt((1.0 - gamma) * sigs2)
    lam = sigma_u / sigma_v

    residual = np.asarray(y, dtype=float) - exog @ beta
    z1 = mu / sigma_u
    z2 = (mu / lam - sign * lam * residual) / sigma_s
    z3 = (residual + sign * mu) / sigma_s

    total = (
        -0.5 * math.log(2.0 * math.pi)
        - math.log(sigma_s)
        - stats.norm.logcdf(z1)
        + stats.norm.logcdf(z2)
        - 0.5 * z3 * z3
    )
    return float(np.sum(total))



def frontier_exponential_loglike(
    theta: np.ndarray,
    y: np.ndarray,
    exog: np.ndarray,
    *,
    cost: bool = False,
) -> float:
    """Normal/exponential frontier log-likelihood, from ``fron_ex.ado``.

    ``theta = [beta, lnsig2v, lnsig2u]`` with ``lnsig2v = ln(sigma_v^2)`` and ``lnsig2u = ln(sigma_u^2)``,
    matching the half-normal path's parameter order so the two are interchangeable from the caller's side.

    ``cost=False`` is a production frontier (``S_COST = 1``), ``cost=True`` a cost frontier (``S_COST = -1``),
    which is how ``frontier.ado`` selects the sign.

        e  = y - x'b
        z  = -S_COST e exp(-lnsig2v/2) - exp((lnsig2v - lnsig2u)/2)
        ll = sum[ -1/2 lnsig2u + 1/2 exp(lnsig2v - lnsig2u) + ln Phi(z) + S_COST e exp(-lnsig2u/2) ]

    The tail is evaluated through ``stats.norm.logcdf`` rather than ``log(norm.cdf)`` for the reason recorded on
    the half-normal version: at ``z = -40`` the term is about -804 while ``log(cdf)`` returns ``-inf`` and
    silently drops the observation.
    """

    return float(np.sum(_exponential_loglike_obs(theta, y, exog, cost=cost)))


def _exponential_loglike_obs(
    theta: np.ndarray, y: np.ndarray, exog: np.ndarray, *, cost: bool
) -> np.ndarray:
    beta = np.asarray(theta, dtype=float)[: exog.shape[1]]
    lnsig2v = float(theta[exog.shape[1]])
    lnsig2u = float(theta[exog.shape[1] + 1])
    sign = -1.0 if cost else 1.0

    residual = np.asarray(y, dtype=float) - exog @ beta
    z = -sign * residual * math.exp(-0.5 * lnsig2v) - math.exp(0.5 * (lnsig2v - lnsig2u))

    total = (
        -0.5 * lnsig2u
        + 0.5 * math.exp(lnsig2v - lnsig2u)
        + stats.norm.logcdf(z)
        + sign * residual * math.exp(-0.5 * lnsig2u)
    )
    return total


def frontier_exponential_gradient(
    theta: np.ndarray,
    y: np.ndarray,
    exog: np.ndarray,
    *,
    cost: bool = False,
) -> np.ndarray:
    """Analytic gradient of :func:`frontier_exponential_loglike`, from ``fron_ex.ado``'s g1/g2/g3.

    Transcribed rather than differentiated: the score in the ado file is the authority, and this project has
    twice been burned by a hand-derived second derivative that looked right and was not.
    """

    g1, g2, g3 = _exponential_derivatives(theta, y, exog, cost=cost)
    return np.r_[exog.T @ g1, g2.sum(), g3.sum()]


def _exponential_scores(
    theta: np.ndarray, y: np.ndarray, exog: np.ndarray, *, cost: bool
) -> np.ndarray:
    g1, g2, g3 = _exponential_derivatives(theta, y, exog, cost=cost)
    return np.column_stack((exog * g1[:, None], g2, g3))


def _exponential_derivatives(
    theta: np.ndarray, y: np.ndarray, exog: np.ndarray, *, cost: bool
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Row derivatives for the linear predictor and both log variances."""
    k = exog.shape[1]
    beta = np.asarray(theta, dtype=float)[:k]
    lnsig2v = float(theta[k])
    lnsig2u = float(theta[k + 1])
    sign = -1.0 if cost else 1.0

    residual = np.asarray(y, dtype=float) - exog @ beta
    z = -sign * residual * math.exp(-0.5 * lnsig2v) - math.exp(0.5 * (lnsig2v - lnsig2u))

    zr = inverse_mills(z)

    half_v = math.exp(-0.5 * lnsig2v)
    half_u = math.exp(-0.5 * lnsig2u)
    ratio = math.exp(lnsig2v - lnsig2u)

    ztd1 = sign * half_v
    ztd2 = 0.5 * sign * residual * half_v - 0.5 * math.exp(0.5 * (lnsig2v - lnsig2u))
    ztd3 = 0.5 * math.exp(0.5 * (lnsig2v - lnsig2u))

    g1 = zr * ztd1 - sign * half_u
    g2 = 0.5 * ratio + zr * ztd2
    g3 = -0.5 - 0.5 * ratio + zr * ztd3 - 0.5 * sign * residual * half_u

    return g1, g2, g3


def _frontier_information(theta, y, x, exponential):
    """Production frontier information in the two log-variance coordinates."""
    e = y - x @ theta[:-2]
    v, u = np.exp(theta[-2:])
    if exponential:
        inv_v, inv_u = 1 / np.sqrt(v), 1 / np.sqrt(u)
        ratio = np.sqrt(v / u)
        z = -e * inv_v - ratio
        a = inv_v
        b = (e * inv_v - ratio) / 2
        c = np.full_like(e, ratio / 2)
    else:
        s = v + u
        pv, pu = v / s, u / s
        a = np.sqrt(u / (v * s))
        z = -e * a
        b = -z * (1 + pv) / 2
        c = z * pv / 2
    mills = inverse_mills(z)
    curvature = mills_curvature(z, mills)
    if exponential:
        xx = curvature * a**2
        xv = curvature * a * b + mills * a / 2
        xu = curvature * a * c - inv_u / 2
        vv = curvature * b**2 - mills * z / 4 - ratio**2 / 2
        vu = curvature * b * c - mills * ratio / 4 + ratio**2 / 2
        uu = curvature * c**2 + mills * ratio / 4 - ratio**2 / 2 - e * inv_u / 4
    else:
        xx = curvature * a**2 + 1 / s
        xv = curvature * a * b + mills * a * (1 + pv) / 2 + e * pv / s
        xu = curvature * a * c - mills * a * pv / 2 + e * pu / s
        square = e**2 / s
        vv = (curvature * b**2 - mills * z * ((1 + pv)**2 - 2 * pv * pu) / 4
              + pv * (pu - square * (pu - pv)) / 2)
        vu = (curvature * b * c + mills * z * (3 * pv**2 - pv) / 4
              + pv * pu * (square - 0.5))
        # fron_hn uses u / s here in place of the calculus
        # expression involving lambda. This changes the Newton path.
        z_uu = 0.75 * e * pu * pv + c / 2
        uu = (curvature * c**2 - mills * z_uu
              + pu * (pv - square * (pv - pu)) / 2)
    cross = x.T @ np.column_stack((xv, xu))
    scales = np.array([[vv.sum(), vu.sum()], [vu.sum(), uu.sum()]])
    return np.block([[(x.T * xx) @ x, cross], [cross.T, scales]])


def _frontier_newton(y, x, beta, residual, intercept, exponential, negative, gradient, maxiter):
    """Moment start and default ML iteration for a production frontier."""
    from westata.estimators.discrete import _newton_iterations

    third = np.mean(residual**3)
    if third >= 0:
        return None  # weakly identified variance component
    mean_factor = 1.0 if exponential else np.sqrt(2 / np.pi)
    skew_factor = -2.0 if exponential else mean_factor * (1 - 4 / np.pi)
    u = (third / skew_factor) ** (2 / 3)
    v = np.mean(residual**2) - (1 if exponential else 1 - mean_factor**2) * u
    start = np.r_[beta, np.log(v if v > 0 else 1e-4), np.log(u)]
    start[intercept] += mean_factor * np.sqrt(u)
    try:
        with np.errstate(over="raise", invalid="raise", divide="raise"):
            solution = _newton_iterations(
                start, maxiter, lambda t: -negative(t), lambda t: -gradient(t),
                lambda t: -_frontier_information(t, y, x, exponential),
                allow_nonconcave=True,
            )
            if solution is None:
                return None
            theta, iterations = solution
            info = _frontier_information(theta, y, x, exponential)
            np.linalg.cholesky(info)
            return optimize.OptimizeResult(x=theta, success=True, status=0, nit=iterations)
    except (np.linalg.LinAlgError, ArithmeticError):
        return None


def frontier_exponential_information(
    theta: np.ndarray,
    y: np.ndarray,
    exog: np.ndarray,
    *,
    cost: bool = False,
) -> np.ndarray:
    """Observed information: minus the Jacobian of the verified analytic gradient.

    A central difference of the gradient converges as eps/h rather than eps/h^2 and involves no cancellation of
    the objective, which is why the half-normal path takes the same route.
    """

    size = theta.size
    step = 1e-6 * np.maximum(np.abs(theta), 1.0)
    jacobian = np.zeros((size, size))
    for column in range(size):
        plus = theta.copy()
        minus = theta.copy()
        plus[column] += step[column]
        minus[column] -= step[column]
        jacobian[:, column] = (
            frontier_exponential_gradient(plus, y, exog, cost=cost)
            - frontier_exponential_gradient(minus, y, exog, cost=cost)
        ) / (2.0 * step[column])
    return -(jacobian + jacobian.T) / 2.0


def frontier_gradient(
    theta: np.ndarray,
    y: np.ndarray,
    exog: np.ndarray,
    *,
    cost: bool = False,
) -> np.ndarray:
    """Analytic gradient of :func:`frontier_loglike`, TRANSCRIBED from ``fron_hn.ado``.

    Written out so the observed information can be obtained by differentiating the *gradient*: the likelihood
    is nearly flat in the direction that raises ``sigma_u`` from zero, and a second difference of the objective
    loses too many digits there (measured on a 600-observation sample with a real ``u ~ |N(0, 0.7^2)|``
    component: SE of ``/lnsig2u`` was 2.73 from the objective Hessian against Stata's 2.70).

    THE ADO'S OWN SCORE, with ``e = y - x'b``, ``S = $S_COST``, ``zr = phi(z)/Phi(z)``::

        z     = -S * e * lambda/sigma
        ztd1  =  S * lambda/sigma
        ztd2  = -S * e * ( -lambda/sigma^2 * (0.5*sigmaV2/sigma) + 1/sigma * (-0.5*lambda) )
        ztd3  = -S * e * ( -lambda/sigma^2 * (0.5*sigmaU2/sigma) + 1/sigma * ( 0.5*lambda) )

        g1    = zr*ztd1 + e/sigma^2
        g2    = zr*ztd2 - 0.5*sigmaV2/sigma^2 + e^2/sigma^3 * (0.5*sigmaV2/sigma)
        g3    = zr*ztd3 - 0.5*sigmaU2/sigma^2 + e^2/sigma^3 * (0.5*sigmaU2/sigma)

    ``e`` does NOT depend on ``S``, so the sign enters in exactly four places -- ``z``, ``ztd1``, ``ztd2``,
    ``ztd3`` -- which is what the audit's 13.173 identified and what four hand-derived attempts got wrong.

    WHY THIS REPLACED A HAND DERIVATION. The previous form was correct for ``cost=False`` (checked to 1e-8) but
    threading ``S`` through it by hand gave a gradient that disagreed with its own objective by a factor of 2
    on the beta block -- measured. This transcription reproduces a central difference of the objective to
    ``1.9e-9`` in BOTH directions, and the score rows sum to it exactly. It is also shorter, because it works
    with ``e`` directly instead of converting back through ``z``.
    """

    values = np.asarray(theta, dtype=float)
    k = exog.shape[1]
    beta = values[:k]
    sigma2_v = math.exp(float(values[k]))
    sigma2_u = math.exp(float(values[k + 1]))
    sigma2 = sigma2_v + sigma2_u
    sigma = math.sqrt(sigma2)
    lam = math.sqrt(sigma2_u / sigma2_v)
    sign = -1.0 if cost else 1.0

    residual = np.asarray(y, dtype=float) - exog @ beta
    z = -sign * residual * lam / sigma
    mills = inverse_mills(z)

    column1 = sign * lam / sigma
    column2 = -sign * residual * (
        -lam / sigma**2 * (0.5 * sigma2_v / sigma) + 1.0 / sigma * (-0.5 * lam)
    )
    column3 = -sign * residual * (
        -lam / sigma**2 * (0.5 * sigma2_u / sigma) + 1.0 / sigma * (0.5 * lam)
    )

    g1 = mills * column1 + residual / sigma**2
    g2 = (
        mills * column2
        - 0.5 * sigma2_v / sigma**2
        + residual**2 / sigma**3 * (0.5 * sigma2_v / sigma)
    )
    g3 = (
        mills * column3
        - 0.5 * sigma2_u / sigma**2
        + residual**2 / sigma**3 * (0.5 * sigma2_u / sigma)
    )

    gradient = np.empty(k + 2, dtype=float)
    gradient[:k] = (exog * g1[:, None]).sum(axis=0)
    gradient[k] = float(np.sum(g2))
    gradient[k + 1] = float(np.sum(g3))
    return gradient


# ---------------------------------------------------------------------------
# nl
# ---------------------------------------------------------------------------


#: How many passes `define()` substitution may take before declaring a cycle.
_DEFINE_MAX_PASSES = 32


def _expand_definitions(expression: str, definitions: "dict[str, str]") -> str:
    """Replace every ``{name:}`` in ``expression`` by its ``define()`` body, iteratively.

    MEASURED on StataNow 19.5: `define(g:exp({b2}*x))` with `{g:}` in the model gives coefficients identical to
    writing `exp({b2}*x)` inline, so this is a notational device and a substitution is the faithful
    implementation.

    The pass loop exists because a definition may refer to another definition. A cap is needed too: without one,
    `define(a:{b:}) define(b:{a:})` expands forever, and a hang is a worse failure than a message.
    """

    if not definitions:
        return expression
    resolved = dict(definitions)
    current = expression
    for _ in range(_DEFINE_MAX_PASSES):
        previous = current
        for name, body in resolved.items():
            current = current.replace("{" + name + ":}", "(" + body + ")")
        if current == previous:
            return current
    raise ValueError(
        "nl: define() did not settle after "
        + str(_DEFINE_MAX_PASSES)
        + " passes; the definitions refer to each other in a cycle ("
        + ", ".join(sorted(resolved))
        + ")"
    )



class Nl:
    """Nonlinear least squares (Stata ``nl``).

    Fits ``y = f(x, theta) + e`` by minimising the residual sum of squares with
    Gauss-Newton or Levenberg-Marquardt, using a whitelisted expression
    (see :func:`compile_expression`). Small-sample covariance options follow
    Stata's ``vce()`` (``gnr``, ``robust``, ``hc2``, ``hc3``, ``cluster``).

    Parameters
    ----------
    endog : array-like
        Dependent variable, length ``n``.
    frame : pandas.DataFrame
        Data frame the expression reads its columns from.
    parameter_names : sequence of str
        Parameter names in reporting order (without the ``/`` prefix).
    predictor : callable
        ``f(values, frame) -> ndarray``, as returned by :func:`compile_expression`.
    has_constant : bool, default=False
        Whether a parameter enters additively, i.e. whether Stata centres the
        total sum of squares and drops one model degree of freedom.
    start : mapping of str to float or None, optional
        Starting values for named parameters.
    formula : str, optional
        Original formula string, recorded for ``e()``.
    model_data : pandas.DataFrame or None, optional
        Estimation data retained for postestimation.

    Returns
    -------
    StataResults
        Obtained from :meth:`fit`; carries ``params``, ``bse``, the residual
        sum of squares and the Stata ``nl`` ``e()`` scalars.

    Raises
    ------
    ValueError
        If ``start`` names an unknown parameter.

    See Also
    --------
    compile_expression : Compile the predictor from an ``nl`` expression.

    Notes
    -----
    Mirrors Stata's ``nl`` (``[R] nl``). Non-convergence raises by default
    (``strict=True``): a non-converged fit is not an estimate. Small-sample
    factors for the covariance were measured against StataNow 19.5 (see the
    module docstring).

    Examples
    --------
    Pseudocode (not executed)::

        model = Nl.from_formula("y = {b0} * exp(-{b1} * x)", data)
        res = model.fit()
        res.params  # Stata: nl (y = {b0}*exp(-{b1}*x))
    """

    _stata_command = "nl"

    def __init__(
        self,
        endog: Any,
        frame: pd.DataFrame,
        parameter_names: Sequence[str],
        predictor: Callable[[Mapping[str, float], pd.DataFrame], np.ndarray],
        *,
        has_constant: bool = False,
        start: Mapping[str, float] | None = None,
        formula: str = "",
        model_data: pd.DataFrame | None = None,
    ) -> None:
        self._y = np.asarray(endog, dtype=float).reshape(-1)
        # NO reset_index: the frame's own row labels are what make residuals traceable back to source rows, which is
        # what Stata's e(sample) preserves.
        self._frame = frame
        self._parameter_names = list(parameter_names)
        self._predictor = predictor
        self._has_constant = bool(has_constant)
        self._start = dict(start) if start else {}
        self._formula = formula
        self._model_data = model_data
        unknown = set(self._start) - set(self._parameter_names)
        if unknown:
            raise ValueError(
                f"nl: start values given for unknown parameters {sorted(unknown)}; "
                f"the parameters are {self._parameter_names}"
            )

    # ------------------------------------------------------------------ build
    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        start: Mapping[str, float] | None = None,
        subset: Any = None,
        weights: Any = None,
        weight_type: str | None = None,
        define: "dict[str, str] | None" = None,
    ) -> "Nl":
        """Build the model from ``"y = {b0} * exp(-{b1} * x)"``.

        Starting values may be given with ``start={"b0": 4, "b1": 0.8}`` or
        inline as ``{b0=4}``; inline values are overridden by ``start``.

        Parameters
        ----------
        formula : str
            ``"y = <expression>"`` in Stata ``nl`` syntax, with parameters in
            braces (e.g. ``{b0}`` or ``{b0=4}`` for an inline start value).
        data : pandas.DataFrame
            Data frame the expression reads its columns from.
        start : mapping of str to float or None, optional
            Starting values, overriding inline ones.
        subset : any, optional
            Row selector (Stata ``if``/``in``).
        weights : array-like or str or None, optional
            Observation weights or a weight-column name.
        weight_type : {'fweight', 'aweight', 'pweight', 'iweight'} or None, optional
            Kind of ``weights``. Enum source:
            ``westata.data.weights.WEIGHT_TYPES``; all four values accepted.
        define : dict of str to str or None, optional
            Stata ``define()`` text substitutions applied before parsing;
            notational only (``[R] nl``).

        Returns
        -------
        Nl
            Model ready for :meth:`fit`.

        Raises
        ------
        ValueError
            For a formula that is not of the form ``y = <expression>``, or whose
            expression uses anything outside the whitelist.
        ConsistencyError
            When the data cannot support the model (unknown column, no
            parameters, more parameters than observations).

        Notes
        -----
        Mirrors Stata's ``nl`` formula syntax (``[R] nl``). ``define()`` is a
        text substitution applied before brace translation; on StataNow 19.5
        ``define(g:exp({b2}*x))`` with ``{g:}`` gave coefficients identical to
        spelling the expression inline.

        Examples
        --------
        Pseudocode (not executed)::

            model = Nl.from_formula("y = {b0} * exp(-{b1} * x)", data, start={"b0": 4})
            model.fit()  # Stata: nl (y = {b0}*exp(-{b1}*x))
        """

        if not isinstance(data, pd.DataFrame):
            raise TypeError("data must be a pandas DataFrame")
        if subset is not None:
            data = data.loc[subset]
        # Labels kept, as in the other from_formula paths: `kept` below are LABELS, so .loc stays correct.

        if "=" not in formula:
            raise ValueError(
                "nl: the formula must be 'y = <expression>' with '=' between the "
                "dependent variable and the model, as in "
                "'y = {b0} * exp(-{b1} * x)'"
            )
        lhs, rhs = formula.split("=", 1)
        lhs = lhs.strip()
        rhs = rhs.strip()
        # `define()` IS A TEXT SUBSTITUTION, applied BEFORE the brace parser sees the expression.
        # MEASURED on StataNow 19.5: `define(g:exp({b2}*x))` with `{g:}` gives coefficients identical
        # to spelling `exp({b2}*x)` inline, so the option is notational and substitution is the
        # faithful handling. It runs before brace translation because the BODIES carry braces of
        # their own ({b2}), which must go through that same translation afterwards.
        if define:
            rhs = _expand_definitions(rhs, dict(define))
        if not lhs:
            raise ValueError("nl: the formula has no dependent variable before '='")
        if lhs not in data.columns:
            raise ConsistencyError(
                f"nl: dependent variable {lhs!r} not found; columns are "
                f"{list(data.columns)}"
            )

        # Stata marks parameters with braces.  Swap each {name} -- or {name=#}
        # when an initial value is written inline -- for a plain identifier.
        parameter_names: list[str] = []
        inline_start: dict[str, float] = {}
        pieces: list[str] = []
        index = 0
        while index < len(rhs):
            character = rhs[index]
            if character != "{":
                pieces.append(character)
                index += 1
                continue
            closing = rhs.find("}", index)
            if closing == -1:
                raise ValueError(f"nl: unclosed '{{' in {rhs!r}")
            declaration = rhs[index + 1 : closing].strip()
            if not declaration:
                raise ValueError("nl: an empty parameter declaration '{}' is not allowed")
            name, _, initial = declaration.partition("=")
            name = name.strip()
            if not name.isidentifier():
                raise ValueError(
                    f"nl: {name!r} is not a valid parameter name; parameter names "
                    "must be identifiers, as in {b0}"
                )
            if initial.strip():
                try:
                    inline_start[name] = float(initial)
                except ValueError:
                    raise ValueError(
                        f"nl: the initial value {initial.strip()!r} for parameter "
                        f"{name!r} is not a number"
                    ) from None
            if name not in parameter_names:
                parameter_names.append(name)
            pieces.append(name)
            index = closing + 1

        expression = "".join(pieces)
        if not parameter_names:
            raise ConsistencyError(
                "nl: the expression contains no parameters; declare them in "
                "braces, as in {b0} * exp(-{b1} * x)"
            )

        variable_names = [column for column in data.columns if column != lhs]
        predictor, has_constant = _parse(expression, parameter_names, variable_names)

        merged_start: dict[str, float] = dict(inline_start)
        if start:
            merged_start.update({str(k): float(v) for k, v in dict(start).items()})

        # DROP THE ROWS STAT'S nl DROPS: those missing the response or an expression variable.
        #
        # Only the columns the expression NAMES are considered. Dropping across every column broke 23
        # weight tests in an earlier attempt, because a weight column may legitimately be NaN outside
        # the sample; those rows are still dropped by the weight machinery, not here.
        _used_columns = [lhs] + [name for name in variable_names if name in expression]
        _missing = data[_used_columns].isna().any(axis=1)
        if bool(_missing.any()):
            data = data.loc[~_missing]

        endog = data[lhs].to_numpy(dtype=float)
        if endog.size <= len(parameter_names):
            raise ConsistencyError(
                f"nl: {endog.size} observations but {len(parameter_names)} "
                "parameters; the model is not identified"
            )
        model = cls(
            endog,
            data,
            parameter_names,
            predictor,
            has_constant=has_constant,
            start=merged_start,
            formula=formula.strip(),
            model_data=data,
        )
        model._weight_spec = None
        if weights is not None or weight_type is not None:
            from westata.data.weights import normalize_weights

            if weights is None:
                raise ConsistencyError("nl: weight_type was supplied without weights")
            if weight_type is None:
                raise ConsistencyError(
                    "nl: weights were supplied without weight_type; specify 'fweight', 'iweight', "
                    "'aweight' or 'pweight'"
                )
            normalized = str(weight_type).strip().lower()
            # IWEIGHT IS ACCEPTED AND BEHAVES EXACTLY LIKE FWEIGHT HERE. MEASURED on StataNow 19.5
            # (`nl (y = {b0} + {b1}*x)` on a 300-row fixture, weights 1..4 summing to 750):
            #
            #   none   b = 2.0424871403, 1.5494064923                     e(N) = 300
            #   fw     b = 2.0187314136, 1.5280347388                     e(N) = 750
            #   iw     b = 2.0187314136, 1.5280347388  e(wtype)=iweight   e(N) = 750
            #   pw     b = 2.0187314136, 1.5280347388  e(vce)=robust      e(N) = 300
            #   aw     b = 2.0187314136, 1.5280347388                     e(N) = 300
            #
            # So `nl` reports the WEIGHT TOTAL for an iweight -- the fweight convention, NOT the
            # row-count one that logit/mlogit/tobit follow. `nl` maximises a SUM of squared
            # residuals, and Stata treats both fweight and iweight as replication there.
            if normalized not in (
                "fweight", "fw", "iweight", "iw", "aweight", "aw", "pweight", "pw"
            ):
                raise ConsistencyError(
                    "nl: weight_type must be 'fweight', 'iweight', 'aweight' or 'pweight'; got "
                    f"{weight_type!r}"
                )
            if isinstance(weights, str):
                if weights not in data.columns:
                    raise ConsistencyError(
                        f"nl: weights names {weights!r}, which is not in the data; columns are "
                        f"{list(data.columns)}"
                    )
                raw = data[weights].to_numpy(dtype=float)
            else:
                raw = np.asarray(weights, dtype=float).reshape(-1)
                if raw.size != endog.size:
                    raise ConsistencyError(
                        f"nl: weights have {raw.size} entries but the model has {endog.size} rows"
                    )
            if np.any(raw <= 0.0):
                raise ConsistencyError("nl: weights must be strictly positive")
            if normalized in ("fweight", "fw") and not np.allclose(np.rint(raw), raw):
                raise ConsistencyError(
                    "nl: frequency weights must be whole numbers, because Stata treats them as "
                    "replication counts"
                )
            # `normalize_weights` only knows the canonical names, so the short aliases have to be
            # expanded BEFORE it sees them -- otherwise `weight_type="iw"` passed this method's own
            # guard and then died inside the weights helper with a different error.
            _canonical = {
                "fw": "fweight", "fweight": "fweight",
                "iw": "iweight", "iweight": "iweight",
                "aw": "aweight", "aweight": "aweight",
                "pw": "pweight", "pweight": "pweight",
            }[normalized]
            model._weight_spec = normalize_weights(raw, _canonical)
            # `e(wexp)` is the weight EXPRESSION Stata echoes back. MEASURED (`nl ... [iw=w]`):
            # e(wexp) = "= w", and the macro is ABSENT for an unweighted fit.
            model._weight_expression = f"= {weights}" if isinstance(weights, str) else ""
        return model

    # -------------------------------------------------------------------- fit
    def _starting_values(self, objective: Callable[[np.ndarray], float]) -> np.ndarray:
        """Starting values: the caller's, refined by a coarse grid search.

        The search is coordinate-wise over :data:`_START_LADDER` (multiplicative,
        because ``nl`` parameters are as often scale parameters as slopes), and
        only replaces a coordinate when it lowers the residual sum of squares.
        A caller-supplied ``start=`` seeds the search rather than being
        overridden, so an explicit value still anchors the fit and the sweep can
        only improve on it.
        """

        names = self._parameter_names
        k = len(names)
        start = np.array(
            [float(self._start.get(name, 1.0)) for name in names], dtype=float
        )
        if k == 0 or len(_START_LADDER) ** k > _START_GRID_LIMIT:
            # Too many parameters for a grid; keep the caller's values (a full
            # factorial would be exponential in k).
            return start

        best = start.copy()
        best_value = objective(best)
        for _ in range(2):
            improved = False
            for position in range(k):
                current = best[position]
                candidates = list(_START_LADDER)
                if current != 0.0:
                    candidates.append(abs(current))
                for magnitude in candidates:
                    for value in (magnitude, -magnitude):
                        if value == current:
                            continue
                        trial = best.copy()
                        trial[position] = value
                        score = objective(trial)
                        if score < best_value:
                            best, best_value, improved = trial, score, True
            if not improved:
                break
        return best

    def fit(
        self,
        cov_type: str | None = None,
        cov_kwds: Mapping[str, Any] | None = None,
        ssc: Any = None,
        *,
        maxiter: int = 200,
        strict: bool = True,
        constraints: Any = None,
        hasconstant: str | None = None,
        noconstant: bool = False,
    ) -> StataResults:
        """Minimise the residual sum of squares.

        Parameters
        ----------
        cov_type : {'nonrobust', 'robust', 'hc2', 'hc3', 'cluster'} or None, optional
            The variance estimator, spelled as Stata's ``vce()`` option:
            ``"nonrobust"`` (Stata's ``vce(gnr)`` default), ``"robust"``,
            ``"hc2"``, ``"hc3"`` or ``"cluster"``.  ``"gnr"`` is accepted as a
            synonym for ``"nonrobust"`` so a caller reading Stata's ``e(vce)``
            does not have to translate. Enum source:
            ``westata.vce.dispatch.SUPPORTED_COV_TYPES``; this command accepts
            the subset nonrobust (``gnr``), robust, HC2, HC3, cluster.
            See the module docstring for the measured small-sample factors.
        cov_kwds : mapping or None, optional
            ``{"groups": <cluster id>}``, required by ``cov_type="cluster"`` and
            ignored otherwise.  The ids must have one entry per observation of the
            estimation sample; a wrong length is refused rather than broadcast.
        ssc : any, optional
            Small-sample correction override; accepted for interface parity.
        maxiter : int, default=200
            Maximum Gauss-Newton iterations and residual-evaluation budget
            for the Levenberg-Marquardt fallback.
        strict : bool, default=True
            Raise :class:`~westata.errors.ConvergenceError` when the optimiser
            does not converge.  **The default is now** ``True``: a non-converged
            NLS fit is not an estimate, and returning one behind a
            ``RuntimeWarning`` is how ``nl (price = {b0}*exp({b1}*mpg))`` came to
            report ``rss 3.42e9`` where Stata reports ``4.54e8``.  Pass
            ``strict=False`` to inspect the optimiser's last iterate.
        constraints : any, optional
            Linear constraints on the parameters (Stata ``constraints()``).
        hasconstant : str or None, optional
            Override whether a parameter enters additively; affects the
            degrees-of-freedom basis (Stata's ``hasconstant()``).
        noconstant : bool, default=False
            Drop the constant from the model (Stata ``noconstant``).
        level : float or None, optional
            Confidence level, a fraction in ``(0, 1)`` or a percentage in
            ``(1, 100)`` (Stata ``level(#)``).

        Returns
        -------
        StataResults
            Parameter estimates, standard errors, residual sum of squares and
            the Stata ``nl`` ``e()`` surface.

        Raises
        ------
        ConvergenceError
            On non-convergence when ``strict=True`` (default).

        See Also
        --------
        compile_expression : Build the predictor this fit uses.

        Notes
        -----
        Mirrors Stata's ``nl`` (``[R] nl``). Small-sample covariance factors
        were measured against StataNow 19.5; ``strict=True`` (the default)
        prevents a non-converged fit from being returned as an estimate.

        Examples
        --------
        Pseudocode (not executed)::

            res = Nl.from_formula("y = {b0} * exp(-{b1} * x)", data).fit()
            res.params  # Stata: nl (y = {b0}*exp(-{b1}*x))
        """

        vce = _normalize_nl_cov_type(cov_type)

        # THE WEIGHTED OBJECTIVE. `least_squares` minimises the norm of whatever `residuals` returns, so
        # multiplying by sqrt(w) achieves weighted least squares for all three weight types at once.
        _spec = getattr(self, "_weight_spec", None)
        _weight_type = None if _spec is None else str(_spec.weight_type).strip().lower()
        _root_w = (
            np.ones(self._y.size, dtype=float)
            if _spec is None
            else np.sqrt(np.asarray(_spec.weights, dtype=float).reshape(-1))
        )
        if _spec is not None and _weight_type in ("pweight", "pw") and cov_type is None:
            # MEASURED: `nl ... [pw=w]` stores e(vce)="robust", so a pweight fit is robust unless the
            # caller asks for something else explicitly.
            vce = _normalize_nl_cov_type("robust")

        names = self._parameter_names
        k = len(names)
        y = self._y
        n = y.size
        if n <= k:
            raise ConsistencyError(
                f"nl: {n} observations but {k} parameters; the model is not "
                "identified"
            )
        # Validate the grouping BEFORE fitting: a 200-iteration optimiser run to
        # then reject the ids is wasted work, and the message is about the
        # caller's argument, not about the fit.
        cluster_groups: np.ndarray | None = None
        if vce == "cluster":
            cluster_groups = _cluster_groups_from_kwds(cov_kwds, n, "nl")
        # vce(hac) takes its lag length through cov_kwds, Stata's `nwest #`.
        _hac_lags = 0
        if vce == "hac" and cov_kwds:
            _hac_lags = int(cov_kwds.get("nwest", cov_kwds.get("lags", cov_kwds.get("lag", 0))) or 0)
            if _hac_lags < 0:
                raise ValueError(f"nl: vce(hac) needs a non-negative lag length; got {_hac_lags}")

        def predict(values: np.ndarray) -> np.ndarray:
            return self._predictor(dict(zip(names, values)), self._frame)

        def residuals(values: np.ndarray) -> np.ndarray:
            # sqrt(w) is what makes least_squares solve the WEIGHTED problem.
            return _root_w * (y - np.asarray(predict(values), dtype=float))

        def objective(values: np.ndarray) -> float:
            with np.errstate(all="ignore"):
                try:
                    residual = residuals(values)
                    total = float(residual @ residual)
                except (ValueError, ZeroDivisionError, FloatingPointError):
                    return 1e12
            return total if np.isfinite(total) else 1e12

        initial = self._starting_values(objective)

        # CONSTRAINTS ARE IMPOSED THROUGH A NULL-SPACE REPARAMETERISATION, the same mechanism the
        # discrete family uses. MEASURED on StataNow 19.5 (`nl (y = {b0} + {b1}*x)`, 300 rows):
        #   unconstrained      b = 1.91810253, 1.53805386
        #   constraint 1 /b1 = 1
        #   with constraints(1)   b = 1.88512709, 1.0
        # NOTE THE CONSTRAINT SYNTAX: `nl` names its parameters `b0`/`b1` and a constraint must refer
        # to them as `/b1`, NOT `[b1]_cons` -- the latter raises r(412) "redundant or inconsistent
        # constraints", which is Stata rejecting the NAME rather than finding a conflict.
        _constraint_matrix = None
        _constraint_rhs = None
        if constraints is not None:
            from westata.estimators._constraints import build_constraint, null_space, particular_solution

            _constraint_matrix, _constraint_rhs = build_constraint(constraints, list(names))
            if _constraint_matrix.shape[1] != k:
                raise ConsistencyError(
                    f"nl: constraints() addresses {_constraint_matrix.shape[1]} parameter(s) but the "
                    f"model has {k}"
                )

        candidate = None
        if _constraint_matrix is None and k and maxiter > 0:
            try:
                with np.errstate(all="ignore"):
                    start = np.array([self._start.get(name, 0.0) for name in names], dtype=float)
                    candidate = _nl_gauss_newton(residuals, start, int(maxiter))
            except (ArithmeticError, ValueError, np.linalg.LinAlgError):
                pass
        final_jacobian = None
        if candidate is not None and objective(candidate[0]) <= objective(initial):
            theta, final_jacobian = candidate
            result = optimize.OptimizeResult(x=theta, success=True, status=1)
        elif _constraint_matrix is None:
            with np.errstate(all="ignore"):
                result = optimize.least_squares(
                    residuals,
                    initial,
                    jac=lambda point: _jacobian(residuals, point),
                    method="lm",
                    xtol=1e-15,
                    ftol=1e-15,
                    gtol=1e-15,
                    max_nfev=max(int(maxiter), 1),
                )
            theta = np.asarray(result.x, dtype=float)
        else:
            # CONSTRAINED: optimise inside the feasible affine set, then map back.
            basis = null_space(_constraint_matrix)
            offset = particular_solution(_constraint_matrix, _constraint_rhs)
            if basis.shape[1] == 0:
                # FULLY DETERMINED BY THE CONSTRAINTS: nothing is left to optimise, so the
                # particular solution IS the answer. A zero-width basis sent into
                # `least_squares` produced
                # `ValueError: zero-size array to reduction operation maximum which has no identity`.
                theta = np.asarray(offset, dtype=float)
                outcome = optimize.OptimizeResult(
                    x=np.zeros(0),
                    fun=np.asarray(residuals(theta), dtype=float),
                    success=True,
                    status=1,
                    message="fully determined by the constraints",
                )

            else:

                def reduced(vector: "np.ndarray") -> "np.ndarray":
                    return residuals(offset + basis @ np.asarray(vector, dtype=float))

                with np.errstate(all="ignore"):
                    outcome = optimize.least_squares(
                        reduced,
                        np.zeros(basis.shape[1]),
                        jac=lambda point: _jacobian(reduced, point),
                        method="lm",
                        xtol=1e-15,
                        ftol=1e-15,
                        gtol=1e-15,
                        max_nfev=max(int(maxiter), 1),
                    )
                theta = offset + basis @ np.asarray(outcome.x, dtype=float)
            # The downstream code reads `result.success`/`result.status`/`result.message` to decide
            # whether to polish and whether to warn. A constrained optimum legitimately has a
            # NON-zero gradient of the FULL objective (it is a stationary point of the reduced one),
            # so the gradient test below must not be applied here -- carry the reduced fit's status.
            result = optimize.OptimizeResult(
                x=theta,
                fun=float(np.sum(np.asarray(outcome.fun, dtype=float) ** 2)),
                success=bool(outcome.success),
                status=int(outcome.status),
                message=f"constraints: {outcome.message}",
            )
        theta = np.asarray(theta, dtype=float)
        best = objective(theta)
        converged = bool(result.success)

        # Polish only when the optimiser stopped for a reason other than the
        # evaluation budget.  ``least_squares`` reports status 0 when
        # ``max_nfev`` is exhausted, so a caller who asked for ``maxiter=1`` gets
        # exactly one iteration rather than a derivative-free polish silently
        # overriding the request.
        if not converged and int(result.status) != 0:
            refined = optimize.minimize(
                objective,
                theta,
                method="Nelder-Mead",
                options={
                    "maxiter": max(2000, int(maxiter) * 20),
                    "xatol": 1e-12,
                    "fatol": 1e-12,
                },
            )
            if float(refined.fun) <= best:
                theta = np.asarray(refined.x, dtype=float)
                best = float(refined.fun)
                converged = bool(refined.success)
        if not converged and best < 1e12:
            converged = _gradient_infinity_norm(objective, theta) < _GRADIENT_TOLERANCE

        _warn_or_raise(
            converged,
            f"nl: the optimiser did not converge ({getattr(result, 'message', '')})",
            strict,
        )

        fitted = np.asarray(predict(theta), dtype=float)
        residual = y - fitted
        # WEIGHTED sums of squares. `least_squares` optimised sum(w*e^2), so every reported quantity that
        # derives from rss must use the same sum or the variance comes out on the wrong scale.
        rss = float((_root_w**2 * residual**2).sum())
        # `e(N)` is a REPORTED quantity. The internal `n` must stay at the row count because StataResults
        # validates the residual length against it -- the same distinction round 14 needed for iweight.
        if _weight_type in ("fweight", "fw", "iweight", "iw"):
            # BOTH REPORT THE WEIGHT TOTAL FOR `nl`. MEASURED on StataNow 19.5: `[fw=w]` and `[iw=w]`
            # both store e(N) = 750 on a 300-row fixture whose weights sum to 750, while
            # `[pw=w]`/`[aw=w]` store the row count (300). That is the OPPOSITE convention from
            # logit/mlogit/tobit, where an iweight reports the row count -- `nl` maximises a sum of
            # squared residuals, so Stata treats both as replication here.
            reported_n = int(round(float((_root_w**2).sum())))
            # The expanded fit carries expanded degrees of freedom too (750 - 2 = 748).
            effective_n = reported_n
        else:
            reported_n = y.size
            effective_n = y.size

        # ``hasconstant(name)`` OVERRIDES THE AUTOMATIC INFERENCE, and only ever in one direction.
        #
        # MEASURED on StataNow 19.5 (150 rows), four separate facts:
        #     hasconstant(b2) on a model with only b0,b1  -> "b2 not found among parameters"; the name IS validated
        #     hasconstant(b0) vs hasconstant(b1)          -> IDENTICAL df_m 1 / r2 .9917384; WHICH name is irrelevant
        #     hasconstant(b0 b1)                          -> r(198) incorrectly specified; only ONE name
        #     hasconstant(...) with noconstant            -> "cannot be combined"; mutually exclusive
        # and the effect appears only when the inference said there was NO constant: a two-parameter model with no
        # constant goes df_m 2 -> 1, while a three-parameter model that already implies one is unchanged.
        #
        # SO IT DECLARES "this model has a constant term", not "this parameter is it" -- which is why the name is
        # only checked for membership. `noconstant` alone leaves df_m untouched (measured: still 2), so it is
        # accepted and simply does nothing here rather than being an error.
        _has_constant = bool(self._has_constant)
        if hasconstant is not None:
            if noconstant:
                raise ConsistencyError(
                    "nl: options hasconstant() and noconstant cannot be combined"
                )
            _name = str(hasconstant).strip()
            if not _name:
                raise ConsistencyError("nl: hasconstant() needs one parameter name")
            if _name not in self._parameter_names:
                raise ConsistencyError(
                    f"nl: {_name!r} not found among parameters; check hasconstant() option. "
                    f"The parameters are {list(self._parameter_names)}"
                )
            _has_constant = True

        # Stata's constant-term test decides the SS basis (see module docstring).
        if _has_constant:
            centre = float(np.mean(y))
            total = float(np.sum((y - centre) ** 2))
            constant_terms = 1
        else:
            total = float(np.sum(y**2))
            constant_terms = 0
        mss = total - rss
        r2 = 1.0 - rss / total if total > 0 else float("nan")

        # The weighted Gauss-Newton bread is J'WJ, so the Jacobian carries the SAME sqrt(w) as the
        # residuals. Leaving it unweighted made every weighted variance come out on the wrong scale.
        jacobian = _jacobian(predict, theta) * _root_w[:, None]
        if final_jacobian is not None:
            # Relative steps near zero can amplify cancellation and make
            # collinear columns appear independent. Verify rank with the
            # scale-aware derivative before using the final Gauss-Newton steps.
            _gauss_newton_bread(jacobian, names, prediction_scale=float(np.max(np.abs(fitted))))
            jacobian = final_jacobian

        if _constraint_matrix is not None:
            # A CONSTRAINED DIRECTION HAS EXACTLY ZERO COVARIANCE, and Stata prints it that way.
            # MEASURED (`nl (y = {b0} + {b1}*x)` with `constraint 1 /b1 = 1`): e(V) is
            # [[0.004374221405738577, 0.0], [0.0, 0.0]] -- the whole constrained row and column are
            # zero, not merely small. The null-space fit only estimates the FREE directions, so the
            # Jacobian has to be projected onto that basis before the bread is formed.
            from westata.estimators._constraints import null_space

            basis = null_space(_constraint_matrix)
            projected = jacobian @ basis
            try:
                free_bread = np.linalg.inv(projected.T @ projected)
            except np.linalg.LinAlgError:
                free_bread = np.linalg.pinv(projected.T @ projected)
            bread = basis @ free_bread @ basis.T
            covariance = bread * (rss / float(max(effective_n - (k - _constraint_matrix.shape[0]), 1)))
            covariance = (covariance + covariance.T) / 2.0
        prediction_scale = float(np.max(np.abs(fitted)))

        # ---- degrees of freedom, as Stata derives them
        # ``nl.ado:936-963``: without clustering, ``df_m = e(rank) - const`` with
        # ``rank`` the number of parameters, ``df_t = N - const`` and
        # ``df_r = df_t - df_m``.  Under clustering the auxiliary VCE regression
        # (``nl.ado:933``) posts its OWN ``e(rank)`` -- the rank of the cluster
        # meat, which is ``min(k, G-1)`` -- and then ``nl.ado:961-963`` replaces
        # ``df_t``/``df_r`` with ``G``/``G-1``.  Measured on G = 2..20 with k = 2
        # and k = 3: e(rank) = min(k, G-1), e(df_m) = rank - const, e(df_t) = G,
        # e(df_r) = G-1, e(rmse) = sqrt(rss/(n-rank)),
        # e(r2_a) = 1-(1-r2)*G/(G-1), and the printed P>|t| uses t(G-1).
        # A CONSTRAINED PARAMETER IS NOT ESTIMATED, so it leaves `df_m` and returns to `df_r`.
        # MEASURED (`nl ... constraints(1)` with one restriction on two parameters): Stata stores
        # e(df_m) = 0 and e(df_r) = 299 against 1 and 298 for the free fit, i.e. `rank` drops by one
        # per independent restriction.
        _n_restrictions = 0 if _constraint_matrix is None else int(_constraint_matrix.shape[0])
        # `df_m` cannot go negative: with every parameter restricted nothing is estimated, so the
        # model test has zero degrees of freedom (Stata's own `df_m = rank - const` bottoms out at 0
        # the same way).
        rank = max(k - _n_restrictions, 0)
        df_t = effective_n - constant_terms
        if vce == "cluster":
            assert cluster_groups is not None
            n_groups = int(np.unique(cluster_groups).size)
            rank = min(k, n_groups - 1)
            df_t = n_groups
            df_m = rank - constant_terms
            # ``nl.ado:961-963`` OVERWRITES both: ``df_r = e(N_clust) - 1`` and
            # ``df_t = e(N_clust)``, so ``df_r`` is G-1 and NOT ``df_t - df_m``.
            # At G = 6, k = 2 that is df_m = 2 but df_r = 5 (not 4); verified.
            df_r = n_groups - 1
        else:
            # `df_m` is floored at 0: when every parameter is restricted `rank` is 0 and
            # `rank - constant_terms` would go negative, but the model test then has no degrees of
            # freedom at all rather than a negative count.
            df_m = max(rank - constant_terms, 0)
            df_r = df_t - df_m
        # ``e(rmse)`` divides by ``n - e(rank)``, which under clustering is NOT
        # ``e(df_r)``: with G = 2 the residual degrees of freedom is 1 while the
        # RMSE still uses n - rank.
        rmse_denominator = effective_n - rank
        sigma2 = rss / rmse_denominator if rmse_denominator > 0 else float("nan")
        r2_adj = (
            1.0 - (1.0 - r2) * df_t / df_r
            if np.isfinite(r2) and df_r > 0
            else float("nan")
        )
        # "Res. dev." is -2 lnL at the ML scale RSS/n, not at RSS/(n-k).
        if rss > 0:
            log_likelihood = -0.5 * n * (math.log(2.0 * math.pi) + math.log(rss / n) + 1.0)
        else:
            log_likelihood = float("inf")

        if _constraint_matrix is not None:
            # KEEP THE PROJECTED COVARIANCE built above. Recomputing it from the FULL Jacobian would
            # put a non-zero variance on a coefficient that was fixed by the constraint, which is
            # exactly what Stata does not do.
            n_clusters = None
        elif vce == "nonrobust" or vce == "gnr":
            # Rank-checked QR solve, never ``pinv(J'J)``: see the helper's
            # docstring for the measurements that forced it.
            covariance = _gauss_newton_covariance(
                jacobian,
                # `effective_n` is the EXPANDED count for fweight (220), the row count otherwise.
                rss / (effective_n - k),
                names,
                prediction_scale=prediction_scale,
            )
            n_clusters = None
        else:
            covariance, n_clusters = _nl_robust_covariance(
                jacobian,
                # Weighted residuals, matching the weighted Jacobian above.
                _root_w * residual,
                names,
                cov_type=vce,
                groups=cluster_groups,
                prediction_scale=prediction_scale,
                hac_lags=_hac_lags,
            )
        if not np.all(np.isfinite(covariance)):
            raise ConvergenceError(
                "nl: the Gauss-Newton covariance is not finite; the parameters are "
                "likely not identified at this point"
            )

        e: dict[str, Any] = {
            "N": reported_n,
            "df_m": df_m,
            "df_r": float(df_r),
            "df_t": float(df_t),
            "rank": rank,
            "rss": rss,
            "mss": mss,
            "tss": total,
            "r2": r2,
            "r2_a": r2_adj,
            "rmse": float(np.sqrt(sigma2)),
            "sigma": float(np.sqrt(sigma2)),
            "ll": log_likelihood,
            "deviance": -2.0 * log_likelihood,
            "converged": int(converged),
            "n_parameters": k,
            "has_constant": int(constant_terms),
            "cmd": self._stata_command,
            "cmdline": f"nl ({self._formula})" if self._formula else "nl",
            # ``nl.ado:1103-1124``: e(vce) is the lowercase option token and
            # e(vcetype) the display label, which is EMPTY for the gnr default.
            "vce": vce,
            "vcetype": _NL_VCETYPE[vce],
        }
        if _weight_type is not None:
            # MEASURED on StataNow 19.5: `nl` stores e(wtype) for every weight type, and
            # e(wexp) = "= w" alongside it. The macros are ABSENT for an unweighted fit.
            _wtype_label = {
                "fw": "fweight", "fweight": "fweight",
                "iw": "iweight", "iweight": "iweight",
                "aw": "aweight", "aweight": "aweight",
                "pw": "pweight", "pweight": "pweight",
            }.get(str(_weight_type).strip().lower(), str(_weight_type))
            e["wtype"] = _wtype_label
            _weight_expression = getattr(self, "_weight_expression", "")
            if _weight_expression:
                e["wexp"] = str(_weight_expression)
        if n_clusters is not None:
            # ``nl.ado:1105-1107`` posts the count under ``e(N_clust)`` and the
            # variable name under ``e(clustvar)``; the summary renderer needs both
            # to print "(Std. err. adjusted for N clusters in <var>)".
            e["N_clust"] = n_clusters
            e["clustvar"] = self._cluster_name(cov_kwds)
            e.setdefault("_cluster_names", [e["clustvar"]] if e["clustvar"] else [])

        return StataResults(
            params=theta,
            param_names=[f"/{name}" for name in names],
            cov=covariance,
            resid=residual,
            fittedvalues=fitted,
            nobs=n,
            # ``df_resid`` is the REFERENCE distribution's df, so under clustering
            # it is G-1: Stata's printed P>|t| uses that (measured by inverting the
            # p-value at G = 2: t = 5.142 -> p = .1223 against t(1), not t(72)).
            df_resid=float(df_r),
            df_model=float(df_m),
            dist="t",
            model_name=self._stata_command,
            cov_type=_NL_COV_TYPE_LABEL[vce],
            e=e,
            model_data=self._model_data,
        )

    @staticmethod
    def _cluster_name(cov_kwds: Mapping[str, Any] | None) -> str:
        """The cluster variable's name, for Stata's "in <var>" note.

        A ``Series`` knows its own name, so ``frame["foreign"]`` reproduces
        ``vce(cluster foreign)``; a bare array carries none and yields ``""``, which
        degrades the note to "(adjusted for N clusters)" instead of inventing a
        variable the caller never wrote.
        """

        groups = dict(cov_kwds or {}).get("groups")
        name = getattr(groups, "name", None)
        return "" if name is None else str(name)


# ---------------------------------------------------------------------------
# frontier
# ---------------------------------------------------------------------------


def _heteroskedastic_names(
    model: Any, uhet: Any, vhet: Any, cm: Any = None
) -> "list[str]":
    """The parameter names `frontier, uhet()`/`vhet()` reports, in the order the DESIGN columns are laid out.

    MEASURED on StataNow 19.5, the two equations are laid out differently:

        uhet(z)   lnsig2u: z      then lnsig2u: _cons
        vhet(z)   lnsig2v: _cons  then lnsig2v: z

    so the names must follow each design's own column order rather than a single convention. Pairing `uhet`'s
    order with `vhet`'s design swapped the two `vhet` coefficients while leaving `uhet` correct -- a mismatch
    that no shape check would catch, because both vectors have the same length.
    """

    names: "list[str]" = []
    # `cm()` NAMES ITS OWN EQUATION, covariate BEFORE constant -- the same covariate-first order
    # `uhet` uses, and the reason it cannot share the vhet branch below.
    if cm is not None:
        # `cm()` BELONGS TO THE TNORMAL FAMILY, so its variance parameters carry tnormal's names
        # (`/lnsigma2` and `/lgtgamma`), not the half-normal pair -- Stata prints exactly these in
        # the `cm(z)` output. Only the `mu` equation differs from a plain tnormal fit.
        names.extend("/mu:" + item for item in (getattr(model, "_het_cm_names", []) or []))
        names.append("/mu:_cons")
        # ORDER IS [beta, mu block, ivl_gamma, ln_sigs2] -- the likelihood reads ivl_gamma BEFORE
        # ln_sigs2 -- so the names must follow that, not the order the ado file lists them in the
        # docstring. Stata prints lgtgamma 1.8346128 and lnsigma2 -1.3102045 on this fixture.
        names.extend(["/lgtgamma", "/lnsigma2"])
        return names
    for label, design, attribute, constant_first in (
        ("lnsig2v", vhet, "_het_vhet_names", True),
        ("lnsig2u", uhet, "_het_uhet_names", False),
    ):
        if design is None:
            names.append("/" + label)
            continue
        covariates = ["/" + label + ":" + item for item in (getattr(model, attribute, []) or [])]
        constant = ["/" + label + ":_cons"]
        names.extend(constant + covariates if constant_first else covariates + constant)
    return names



class Frontier:
    """Stochastic production frontier (Stata ``frontier``), half-normal.

    The model is ``y = x'b + v - u`` with ``v ~ N(0, sigma_v^2)`` and
    ``u ~ |N(0, sigma_u^2)|``.  See the module docstring for the likelihood and
    the parameterisation.

    Parameters
    ----------
    endog : array-like
        Dependent variable, length ``n``.
    exog : array-like
        Design matrix ``n x k`` (include a constant to match Stata).
    param_names : sequence of str
        Names for the ``k`` design columns.
    distribution : {'halfnormal', 'exponential'}, default='halfnormal'
        Inefficiency distribution. 'hnormal' is an accepted Stata alias of
        'halfnormal'. Enum source: ``westata.estimators.nonlinear`` (values
        validated by ``_normalize_distribution``).
    model_data : pandas.DataFrame or None, optional
        Estimation data retained for postestimation.
    cost : bool, default=False
        Cost-frontier sign convention (Stata ``frontier, cost``).
    uhet : str or None, optional
        Covariates for the u (inefficiency) heteroskedasticity equation
        (Stata ``uhet()``).
    vhet : str or None, optional
        Covariates for the v (error) heteroskedasticity equation (Stata ``vhet()``).
    cm : str or None, optional
        Conditional-mean covariates (Stata ``cm()``); valid only with
        ``distribution(tnormal)``.

    Returns
    -------
    StataResults
        Obtained from :meth:`fit`; carries ``params`` (including the log
        variance parameters) and Stata's ``frontier`` ``e()`` scalars.

    Raises
    ------
    ValueError
        If ``param_names`` does not match ``exog``'s column count.

    See Also
    --------
    frontier_loglike : The likelihood maximised for the half-normal case.

    Notes
    -----
    Mirrors Stata's ``frontier`` (``frontier.sthlp``, ``fron_hn.ado``).
    ``distribution(hnormal)`` and the default give identical coefficients on
    StataNow 19.5. ``uhet``/``vhet`` are refused with tnormal (Stata r(198)),
    and ``cm()`` is valid only with tnormal.

    Examples
    --------
    Pseudocode (not executed)::

        res = Frontier.from_formula("y ~ x1 + x2", data).fit()
        res.params  # Stata: frontier y x1 x2
    """

    _stata_command = "frontier"

    def __init__(
        self,
        endog: Any,
        exog: Any,
        *,
        param_names: Sequence[str],
        distribution: str = "halfnormal",
        model_data: pd.DataFrame | None = None,
        cost: bool = False,
        uhet: str | None = None,
        vhet: str | None = None,
        cm: str | None = None,
    ) -> None:
        self._y = np.asarray(endog, dtype=float).reshape(-1)
        X = np.asarray(exog, dtype=float)
        if X.ndim == 1:
            X = X.reshape(-1, 1)
        self._X = X
        self._param_names = list(param_names)
        if len(self._param_names) != X.shape[1]:
            raise ValueError(
                f"param_names has {len(self._param_names)} entries but exog has "
                f"{X.shape[1]} columns"
            )
        self._distribution = _normalize_distribution(distribution)
        self._model_data = model_data
        #: Cost frontier flag, from `frontier, cost`. Sign convention: `fron_hn.ado:4-6`.
        self._cost = bool(cost)
        #: Heteroskedasticity covariates, from `frontier, uhet()` / `vhet()`. Stata turns each
        #: log-variance into its own EQUATION when these are given (`frontier.ado`'s model
        #: statement), which is why the parameter vector grows by the covariate count.
        self._uhet = uhet
        self._vhet = vhet
        #: Conditional-mean covariates, from `frontier, cm()`. Valid only with
        #: `distribution(tnormal)`, where it turns the truncated-normal MEAN into an equation.
        self._cm = cm

    # ------------------------------------------------------------------ build
    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        distribution: str = "halfnormal",
        subset: Any = None,
        freq_weights: str | None = None,
        pweight: str | None = None,
        cost: bool = False,
        uhet: str | Sequence[str] | None = None,
        vhet: str | Sequence[str] | None = None,
        cm: str | Sequence[str] | None = None,
    ) -> "Frontier":
        """Build the model from ``"y ~ x1 + x2"``.

        Parameters
        ----------
        formula : str
            patsy formula such as ``"y ~ x1 + x2"``.
        data : pandas.DataFrame
            Estimation data.
        distribution : {'halfnormal', 'exponential'}, default='halfnormal'
            Inefficiency distribution (Stata ``distribution()``); ``hnormal``
            is accepted as a Stata alias. Enum source:
            ``westata.estimators.nonlinear`` (validated by
            ``_normalize_distribution``).
        subset : any, optional
            Row selector (Stata ``if``/``in``).
        freq_weights : str or None, optional
            Name of a frequency-weight column (Stata ``[fw]``).
        pweight : str or None, optional
            Name of a sampling-weight column (Stata ``[pw]``).
        cost : bool, default=False
            Cost-frontier sign convention (Stata ``, cost``).
        uhet, vhet : str or sequence of str or None, optional
            Covariates for the u/v heteroskedasticity equations (Stata
            ``uhet()``/``vhet()``); refused with tnormal.
        cm : str or sequence of str or None, optional
            Conditional-mean covariates (Stata ``cm()``); valid only with tnormal.

        Returns
        -------
        Frontier
            Model ready for :meth:`fit`.

        Raises
        ------
        UnsupportedError
            For any ``distribution`` other than half-normal.  It is raised here,
            at model construction, rather than deferred to ``fit``.

        Notes
        -----
        Mirrors Stata's ``frontier`` (``frontier.sthlp``). ``uhet``/``vhet``
        with tnormal is r(198) on StataNow 19.5; ``cm()`` requires tnormal.

        Examples
        --------
        Pseudocode (not executed)::

            model = Frontier.from_formula("y ~ x1 + x2", data)
            model.fit()  # Stata: frontier y x1 x2
        """

        if not isinstance(data, pd.DataFrame):
            raise TypeError("data must be a pandas DataFrame")
        # Validate the option before touching the data so the failure is about
        # the option and not about the sample.
        _normalize_distribution(distribution)
        # `cm()` IS ONLY MEANINGFUL FOR tnormal -- `frontier.sthlp` says "only with d(tnormal)"
        # and Stata enforces it. Refused at construction so the message names the option.
        if str(distribution).strip().lower() != "tnormal" and cm is not None:
            raise UnsupportedError(
                "frontier: cm() may be used only with distribution(tnormal); it models the "
                "truncated-normal mean, which the other distributions do not have"
            )
        # `uhet`/`vhet` ARE REFUSED WITH tnormal, AS STATS DOES. MEASURED on StataNow 19.5:
        #
        #     frontier y x, distribution(tnormal) uhet(z)
        #     uhet not allowed with truncated-normal models            r(198)
        #
        # raised at construction so the failure names the option combination rather than surfacing
        # from inside the optimiser.
        if str(distribution).strip().lower() == "tnormal" and (uhet is not None or vhet is not None):
            raise UnsupportedError(
                "frontier: uhet() and vhet() may not be used with distribution(tnormal); "
                "Stata refuses the combination too (uhet not allowed with truncated-normal models)"
            )
        if subset is not None:
            data = data.loc[subset]
        # Labels kept (see the nl path above): `kept` are LABELS, so .loc stays.

        if "~" not in formula:
            raise ValueError(
                "frontier: the formula must be 'y ~ x1 + x2', as in "
                "'y ~ x1 + x2'"
            )
        lhs = formula.split("~", 1)[0].strip()
        if lhs not in data.columns:
            raise ConsistencyError(
                f"frontier: dependent variable {lhs!r} not found; columns are "
                f"{list(data.columns)}"
            )

        X, names, kept = build_design(formula, data)

        if freq_weights is not None:
            # SWEIGHT MEANS ROW EXPANSION for `frontier`. MEASURED: on the seeded 200-observation
            # sample with fw in {1,2,3} Stata reports NOBS 399 and x1 .5771242 (.0310725), which
            # expanding the rows and refitting unweighted reproduces to every printed digit.
            # `iweight` is identical to fweight for this command; `aweight` is rejected (r101) and
            # `pweight` is a DIFFERENT estimator (x1 .5536315, se .0435072), so neither is offered.
            if not isinstance(freq_weights, str):
                raise ConsistencyError(
                    "frontier: freq_weights must be the NAME of a column, not "
                    f"{type(freq_weights).__name__}; the formula interface looks the column up in "
                    "the data it was given, e.g. freq_weights='fw'"
                )
            if freq_weights not in data.columns:
                raise ConsistencyError(
                    f"frontier: freq_weights names {freq_weights!r}, which is not in the data; "
                    f"columns are {list(data.columns)}"
                )
            weights = data.loc[kept, freq_weights].to_numpy(dtype=float)
            if np.any(weights < 0):
                raise ConsistencyError("frontier: frequency weights must be non-negative")
            counts = np.rint(weights).astype(int)
            rows = np.repeat(np.arange(X.shape[0]), counts)
            if rows.size == 0:
                raise ConsistencyError(
                    "frontier: the frequency weights are all zero, so there is no sample to fit"
                )
            X = X[rows]
            response = data.loc[kept, lhs].to_numpy(dtype=float)[rows]
            model_data = data.loc[kept].copy().iloc[rows].reset_index(drop=True)
        else:
            response = data.loc[kept, lhs].to_numpy(dtype=float)
            model_data = data.loc[kept].copy()

        model = cls(
            response,
            X,
            param_names=names,
            distribution=distribution,
            model_data=model_data,
            cost=cost,
        )
        # The table's row-name column is headed with the dependent variable; without this
        # it printed blank.
        model._response_name = lhs

        # PWEIGHT is a DIFFERENT estimator from fweight, so it is stored rather than expanded.
        # MEASURED: maximising sum_i w_i lnL_i reproduces Stata's pweight point estimates exactly
        # ([.5536315, .3102606, 1.079278] vs [.5536315, .3102607, 1.079278]), and `[pw=w] vce(robust)`
        # returns IDENTICAL standard errors to `[pw=w]` alone -- pweight implies the robust VCE.
        #
        # ACCURACY, stated honestly: the standard errors match to about 1e-4 relative, NOT to the
        # 1e-6 this project achieves elsewhere. The gap comes from the numerically differenced
        # weighted Hessian (the unweighted path avoids it by differentiating the analytic gradient).
        # Tests assert 3e-4 so the achieved accuracy is recorded rather than overstated -- do not
        # tighten that tolerance without first improving the bread.
        model._pweights = None
        if pweight is not None:
            if freq_weights is not None:
                raise ConsistencyError(
                    "frontier: fweight and pweight cannot be combined; Stata treats them as "
                    "different estimators"
                )
            if not isinstance(pweight, str):
                raise ConsistencyError(
                    "frontier: pweight must be the NAME of a column, not "
                    f"{type(pweight).__name__}; pass e.g. pweight='pw'"
                )
            if pweight not in data.columns:
                raise ConsistencyError(
                    f"frontier: pweight names {pweight!r}, which is not in the data; columns are "
                    f"{list(data.columns)}"
                )
            values = data.loc[kept, pweight].to_numpy(dtype=float)
            if np.any(values <= 0):
                raise ConsistencyError("frontier: pweight values must be strictly positive")
            # Rows were possibly expanded above (fweight); np.repeat with empty counts keeps the
            # alignment when pweight is used alone.
            model._pweights = values
        # `uhet()`/`vhet()` BUILD THE TWO VARIANCE EQUATIONS. MEASURED on StataNow 19.5, Stata prints these
        # equations with the COVARIATE BEFORE THE CONSTANT, so `uhet` is built as [z, 1] and `vhet` as
        # [1, z]. Reading either the other way round made the log-likelihood miss by 173 units -- see the
        # note in `frontier_heteroskedastic_loglike`.
        for _name, _value in (("uhet", uhet), ("vhet", vhet)):
            if _value is None:
                continue
            _columns = [_value] if isinstance(_value, str) else list(_value)
            _missing = [item for item in _columns if item not in data.columns]
            if _missing:
                raise ValueError(
                    f"frontier: {_name}() names column(s) not in the data: "
                    + ", ".join(_missing)
                )
            _covariates = [data[item].to_numpy(float) for item in _columns]
            if _name == "uhet":
                _design = np.column_stack(_covariates + [np.ones(len(data))])
            else:
                _design = np.column_stack([np.ones(len(data))] + _covariates)
            setattr(model, "_het_" + _name, _design)
            setattr(model, "_het_" + _name + "_names", _columns)
        # `cm()` MODELS THE TRUNCATED-NORMAL MEAN. Stata's e(b) for `cm(z)` prints `mu: z` BEFORE
        # `mu: _cons` -- the covariate-first order `uhet` uses -- so the design is built that way and the
        # names follow it. MEASURED: e(ll) -382.80537 for `cm(z)` against -383.48865 without.
        if cm is not None:
            _cm_columns = [cm] if isinstance(cm, str) else list(cm)
            _cm_missing = [item for item in _cm_columns if item not in data.columns]
            if _cm_missing:
                raise ValueError(
                    "frontier: cm() names column(s) not in the data: "
                    + ", ".join(_cm_missing)
                )
            model._het_cm = np.column_stack(
                [data[item].to_numpy(float) for item in _cm_columns] + [np.ones(len(data))]
            )
            model._het_cm_names = _cm_columns
        return model

    # -------------------------------------------------------------------- fit
    def fit(
        self,
        cov_type: str | None = None,
        cov_kwds: Mapping[str, Any] | None = None,
        ssc: Any = None,
        *,
        maxiter: int = 500,
        technique: str | None = None,
        strict: bool = False,
        constraints: Any = None,
        cost: bool | None = None,
    ) -> StataResults:
        """Maximise the half-normal frontier likelihood.

        ``constraints`` imposes Stata's ``constraints()``. Stata applies
        constraints in the UNTRANSFORMED metric and the reference must be
        ``[y]x1 = 1``; ``/x1 = 1``, ``[x1]x1 = 1`` and ``[frontier]x1 = 1`` are
        silently accepted by Stata but have no effect (the estimates are
        bit-identical to the unconstrained fit).

        Parameters
        ----------
        cov_type : {'nonrobust', 'robust', 'cluster', 'opg'} or None, optional
            Stata ``vce()``; ``None`` means ``nonrobust`` and ``'oim'`` is an
            accepted alias. ``vce(bootstrap)``/``vce(jackknife)`` are not
            implemented. Enum source:
            ``westata.vce.dispatch.SUPPORTED_COV_TYPES``; this command accepts
            the subset nonrobust (oim), robust, cluster, opg.
        cov_kwds : mapping or None, optional
            Extra VCE keywords, e.g. cluster groups.
        ssc : any, optional
            Small-sample correction override; accepted for interface parity.
        maxiter : int, default=500
            Maximum optimiser iterations.
        technique : {None, "bfgs"}, optional
            Use "bfgs" to bypass the default Newton iteration and use
            the gradient-based solver with its tighter stopping rule.
        strict : bool, default=False
            Raise on non-convergence instead of warning.
        constraints : any, optional
            Stata ``constraints()``. NOTE Stata applies constraints in the
            UNTRANSFORMED metric and the reference must be ``[y]x1 = 1``;
            other equation spellings are silently accepted by Stata but have
            no effect.
        cost : bool or None, optional
            Cost-frontier sign convention (Stata ``, cost``); ``None`` uses
            the value set at construction.
        level : float or None, optional
            Confidence level, a fraction in ``(0, 1)`` or a percentage in
            ``(1, 100)`` (Stata ``level(#)``).

        Returns
        -------
        StataResults
            Coefficients including the log-variance parameters, standard
            errors and Stata's ``frontier`` ``e()`` scalars.

        Raises
        ------
        ValueError
            If ``cov_type`` is outside the accepted set.

        See Also
        --------
        frontier_loglike : The likelihood being maximised.

        Notes
        -----
        Mirrors Stata's ``frontier`` (``frontier.sthlp:50``). The constraint
        equation-name behaviour was measured on StataNow 19.5; a wrong name
        fails open there, which is why the numbers are pinned rather than the
        option. ``vce(bootstrap)``/``vce(jackknife)`` are not implemented.

        Examples
        --------
        Pseudocode (not executed)::

            res = Frontier.from_formula("y ~ x1 x2", data).fit(cov_type="robust")
            res.params  # Stata: frontier y x1 x2, vce(robust)
        """

        # `cost` may be given here or at construction. The instance value is the authority when the
        # argument is omitted, so `from_formula(..., cost=True).fit()` behaves as the caller asked
        # instead of silently fitting the production frontier.
        if cost is None:
            cost = bool(getattr(self, "_cost", False))
        cost = bool(cost)

        requested = "nonrobust" if cov_type is None else str(cov_type).strip()
        if requested.lower() not in (
            "nonrobust", "oim", "robust", "cluster", "opg", "jackknife", "bootstrap"
        ):
            raise ValueError(
                "frontier: cov_type must be 'nonrobust' (vce(oim)), 'robust', 'cluster' or 'opg'; "
                f"got {cov_type!r}. Stata's frontier also offers vce(bootstrap) and vce(jackknife), "
                "which are not implemented here."
            )
        _canonical = requested.lower()
        if _canonical == "oim":
            _canonical = "nonrobust"
        _groups = None
        if _canonical == "cluster":
            _kwds = dict(cov_kwds or {})
            _groups = _kwds.get("groups")
            if _groups is None:
                raise ConsistencyError(
                    "frontier: cov_type='cluster' requires cov_kwds={'groups': ...} naming the "
                    "cluster variable"
                )
            _groups = np.asarray(_groups).reshape(-1)
            if _groups.size != np.asarray(self._y).reshape(-1).size:
                raise ConsistencyError(
                    f"frontier: cov_kwds['groups'] has {_groups.size} entries but the model has "
                    f"{np.asarray(self._y).reshape(-1).size} observations"
                )
        # `frontier.sthlp:147-153` spells the three options hnormal / exponential / tnormal, while this
        # package's canonical names are halfnormal / exponential / truncatednormal. MEASURED on StataNow 19.5
        # (400 rows): `distribution(hnormal)` and the default `frontier` return the SAME e(b) to every digit, so
        # accepting the Stata spelling is an alias, not a new model.
        _distribution_key = {
            "halfnormal": "halfnormal",
            "hnormal": "halfnormal",
            "exponential": "exponential",
        }.get(str(self._distribution).strip().lower(), str(self._distribution).strip().lower())
        if _distribution_key not in ("halfnormal", "exponential", "tnormal"):
            raise UnsupportedError(
                f"frontier: distribution={self._distribution!r} is not implemented; "
                "supported values are 'halfnormal' (Stata's 'hnormal'), 'exponential' "
                "and 'tnormal'."
            )
        exponential = _distribution_key == "exponential"
        tnormal = _distribution_key == "tnormal"

        # `uhet`/`vhet` ARE REFUSED WITH tnormal, AS STATS DOES. MEASURED on StataNow 19.5:
        #
        #     frontier y x, distribution(tnormal) uhet(z)
        #     uhet not allowed with truncated-normal models            r(198)
        #
        # so this reproduces a restriction rather than inventing one.
        if tnormal and (getattr(self, "_uhet", None) or getattr(self, "_vhet", None)):
            raise UnsupportedError(
                "frontier: uhet() and vhet() may not be used with distribution(tnormal); "
                "Stata refuses the combination too (uhet not allowed with truncated-normal models)"
            )

        # PWEIGHT: weighted maximum likelihood, with the VCE forced to robust -- Stata's convention
        # for sampling weights, and MEASURED here: `frontier y x, [pw=w] vce(robust)` returns the
        # same estimates AND standard errors as `[pw=w]` alone.
        _pweights = getattr(self, "_pweights", None)
        if _pweights is not None:
            _pweights = np.asarray(_pweights, dtype=float).reshape(-1)
            if _pweights.size != np.asarray(self._y).reshape(-1).size:
                raise ConsistencyError(
                    f"frontier: pweight has {_pweights.size} entries but the model has "
                    f"{np.asarray(self._y).reshape(-1).size} observations"
                )
            if _canonical == "nonrobust":
                _canonical = "robust"

        y, X = self._y, self._X
        _het_u = getattr(self, "_het_uhet", None)
        _het_v = getattr(self, "_het_vhet", None)
        _het_cm = getattr(self, "_het_cm", None)
        n, k = X.shape
        if n <= k + 2:
            raise ConsistencyError(
                f"frontier: {n} observations but {k + 2} parameters; the model is "
                "not identified"
            )
        has_constant = any(name == "Intercept" for name in self._param_names)

        scalar_exponential = exponential and _het_cm is None and _het_u is None and _het_v is None
        score_rows = _exponential_scores if scalar_exponential else frontier_scores

        def loglike(theta: np.ndarray) -> float:
            if _het_cm is not None:
                base = frontier_conditional_mean_loglike(theta, y, X, _het_cm, cost=cost)
            elif _het_u is not None or _het_v is not None:
                base = frontier_heteroskedastic_loglike(
                    theta, y, X, cost=cost, uhet=_het_u, vhet=_het_v
                )
            elif tnormal:
                base = frontier_tnormal_loglike(theta, y, X, cost=cost)
            elif exponential:
                rows = _exponential_loglike_obs(theta, y, X, cost=cost)
                return float(rows.sum() if _pweights is None else _pweights @ rows)
            else:
                base = frontier_loglike(theta, y, X, cost=cost)
            if _pweights is not None:
                # sum_i w_i lnL_i, built from the row form so the weighting is explicit.
                rows = frontier_loglike_obs(theta, y, X, cost=cost)
                if np.all(np.isfinite(rows)):
                    base = float(np.sum(_pweights * rows))
            return base

        def negative(theta: np.ndarray) -> float:
            total = loglike(theta)
            return -total if np.isfinite(total) else 1e12

        beta0, *_ = np.linalg.lstsq(X, y, rcond=None)
        residual0 = y - X @ beta0
        variance0 = max(float(np.var(residual0)), 1e-6)
        if exponential:
            # frontier.ado lines 347-350: sigma2_u = (-S_COST m3 / 2)^(2/3), sigma2_v = m2 - sigma2_u with a
            # 1e-4 floor. S_COST is 1 here (production frontier).
            third = float(np.mean((residual0 - residual0.mean()) ** 3))
            sigma2_u0 = (-third / 2.0) ** (2.0 / 3.0) if -third / 2.0 > 0 else variance0 / 2.0
            sigma2_v0 = variance0 - sigma2_u0
            if not np.isfinite(sigma2_v0) or sigma2_v0 <= 0:
                sigma2_v0 = 1e-4
            if not np.isfinite(sigma2_u0) or sigma2_u0 <= 0:
                sigma2_u0 = variance0 / 2.0
            start = np.concatenate(
                [beta0, [math.log(sigma2_v0), math.log(sigma2_u0)]]
            )
        else:
            # Split the OLS variance evenly between the two components.
            if tnormal:
                # `fron_tn2.ado` parameterises the location block as `mu` itself and the scale as
                # ln(sigma_s^2) with gamma = sigma_u^2/sigma_s^2. Start mu at zero (the half-normal
                # case) and put the whole residual variance in sigma_s^2.
                # ORDER IS [beta, mu, ivl_gamma, ln_sigs2] (`fron_tn2.ado:26-29`). Start mu at zero
                # (the half-normal case), ivl_gamma far negative so gamma is near zero -- most of the
                # variance is noise in a frontier fit -- and put the residual variance in
                # ln(sigma_s^2). Starting ivl_gamma at 0 pins gamma at .5, which is far from the
                # optimum and left all three auxiliary parameters unconverged.
                start = np.concatenate(
                    [beta0, [0.0, -3.0, math.log(variance0)]]
                )
            else:
                # Split the OLS variance evenly between the two components.
                start = np.concatenate([beta0, [math.log(variance0) - math.log(2.0)] * 2])

        # HETEROSKEDASTIC BLOCKS: one coefficient per variance-equation column, replacing the scalar
        # pair above. MEASURED on StataNow 19.5: `frontier y x, uhet(z)` reports the lnsig2v equation as
        # `_cons` alone and lnsig2u as `z` then `_cons`, so the vector grows by (columns - 1) per
        # equation. Starting each covariate coefficient at zero reproduces the homoskedastic fit as
        # the starting point, which is the natural null the heteroskedasticity test is against.
        if _het_cm is not None:
            # ORDER IS [beta, cm coefficients, ivl_gamma, ln_sigs2]. The cm coefficients start at
            # zero -- the constant-mean model -- and the mean constant too, the half-normal-like
            # starting point the plain tnormal path also uses.
            _n_cm = _het_cm.shape[1]
            start = np.concatenate(
                [beta0, np.zeros(_n_cm), [0.0, math.log(variance0)]]
            )
        if _het_u is not None or _het_v is not None:
            _n_v = 1 if _het_v is None else _het_v.shape[1]
            _n_u = 1 if _het_u is None else _het_u.shape[1]
            _v_block = np.zeros(_n_v)
            _u_block = np.zeros(_n_u)
            _v_block[_n_v - 1 if _het_v is not None else 0] = math.log(variance0) - math.log(2.0)
            _u_block[_n_u - 1 if _het_u is not None else 0] = math.log(variance0) - math.log(2.0)
            start = np.concatenate([beta0, _v_block, _u_block])

        def gradient_of_negative(theta: np.ndarray) -> np.ndarray:
            # Supplying the analytic gradient removes finite-difference noise from the step direction. On the
            # flat region where sigma_u is barely identified (lnsig2u near -3.8 with sigma_v near 1.1) that is
            # the difference between stopping at |grad| ~ 2e-5 and at ~1e-8: the surface itself is shallow, so
            # the step direction is all an optimiser has to work with.
            if tnormal or _het_u is not None or _het_v is not None:
                # Both non-scalar paths fall back to central differences: the analytic gradients
                # transcribed from the ado files describe the SCALAR variance parameterisation, so
                # feeding them a vector block would be a shape error dressed as a gradient.
                # No analytic gradient for this variant: central differences on the negative
                # log-likelihood. The half-normal and exponential paths have analytic
                # gradients transcribed from their ado files, so this is the one respect in
                # which tnormal is slower rather than different.
                _step = 1e-5
                _values = np.asarray(theta, dtype=float)
                _out = np.empty_like(_values)
                for _position in range(_values.size):
                    _up = _values.copy()
                    _down = _values.copy()
                    _up[_position] += _step
                    _down[_position] -= _step
                    _out[_position] = (negative(_up) - negative(_down)) / (2.0 * _step)
                return _out
            if exponential:
                if _pweights is not None:
                    return -(_pweights @ score_rows(theta, y, X, cost=cost))
                return -frontier_exponential_gradient(theta, y, X, cost=cost)
            return -frontier_gradient(theta, y, X, cost=cost)

        # CONSTRAINTS: the same null-space scheme `nl` uses, applied to the frontier likelihood.
        # `build_constraint` indexes by the model's parameter names, which for this command are the
        # regressor names plus `Intercept` for the constant.
        _constraint_matrix = None
        _constraint_rhs = None
        if constraints is not None:
            from westata.estimators._constraints import (
                build_constraint,
                null_space,
                particular_solution,
            )

            _constraint_matrix, _constraint_rhs = build_constraint(
                constraints, list(self._param_names)
            )
            # `build_constraint` addresses the k REGRESSOR coefficients (the names it was given),
            # but the optimisation vector is `[beta, lnsig2v, lnsig2u]`. Pad with zero columns so a
            # constraint on a slope does not implicitly pin the two variance parameters.
            if _constraint_matrix.shape[1] == k and int(start.size) == k + 2:
                _constraint_matrix = np.hstack(
                    [
                        _constraint_matrix,
                        np.zeros((_constraint_matrix.shape[0], 2), dtype=float),
                    ]
                )
            if _constraint_matrix.shape[1] != int(start.size):
                raise ConsistencyError(
                    "frontier: constraints() addresses "
                    f"{_constraint_matrix.shape[1]} parameter(s) but the model has {start.size}"
                )

        if technique not in (None, "bfgs"):
            raise ValueError("frontier: technique must be None or 'bfgs'")
        newton = None
        if (
            technique is None
            and _constraint_matrix is None and _pweights is None and not cost and not tnormal
            and _het_u is None and _het_v is None and _het_cm is None and has_constant
            and maxiter > 0
        ):
            newton = _frontier_newton(
                y, X, beta0, residual0, self._param_names.index("Intercept"),
                exponential, negative, gradient_of_negative, int(maxiter),
            )
        if newton is not None:
            result = newton
            theta = result.x
        elif _constraint_matrix is None:
            result = optimize.minimize(
                negative,
                start,
                method="BFGS",
                jac=gradient_of_negative,
                options={"maxiter": int(maxiter), "gtol": 1e-10},
            )
            theta = np.asarray(result.x, dtype=float)
        else:
            _basis = null_space(_constraint_matrix)
            _offset = particular_solution(_constraint_matrix, _constraint_rhs)
            if _basis.shape[1] == 0:
                # Fully determined by the constraints: nothing is left to optimise.
                theta = np.asarray(_offset, dtype=float)
                result = optimize.OptimizeResult(
                    x=theta, success=True, status=1,
                    message="fully determined by the constraints",
                )
            else:
                # START INSIDE THE FEASIBLE SET, NEAR THE UNCONSTRAINED OPTIMUM. Starting at
                # `np.zeros` means starting the variance parameters at lnsig2 = 0 (i.e. sigma2 = 1),
                # which is far from the optimum and lets BFGS stop almost immediately -- the
                # constrained fit then came back bit-identical to the free one. Projecting the free
                # optimum's deviation from the particular solution onto the null space gives a start
                # that already satisfies `R theta = r`.
                _free = optimize.minimize(
                    negative,
                    start,
                    method="BFGS",
                    jac=gradient_of_negative,
                    options={"maxiter": int(maxiter), "gtol": 1e-10},
                )
                _delta = np.asarray(_free.x, dtype=float) - _offset
                _start_reduced = _basis.T @ _delta

                def reduced(vector: "np.ndarray") -> float:
                    return negative(_offset + _basis @ np.asarray(vector, dtype=float))

                outcome = optimize.minimize(
                    reduced,
                    _start_reduced,
                    method="BFGS",
                    options={"maxiter": int(maxiter), "gtol": 1e-10},
                )
                theta = _offset + _basis @ np.asarray(outcome.x, dtype=float)
                result = optimize.OptimizeResult(
                    x=theta, success=bool(outcome.success), status=int(outcome.status),
                    message=f"constraints: {outcome.message}",
                )
        best = negative(theta)
        converged = bool(result.success)

        # Skip the polish when the user's own iteration budget is what stopped the
        # optimiser: ``maxiter=1`` must mean one iteration, not "one BFGS
        # iteration plus 4000 Nelder-Mead ones".
        # A BFGS THAT STOPPED ON THE GRADIENT TOLERANCE HAS ALREADY SUCCEEDED, even when
        # `success` is False -- scipy sets that flag for a gtol termination. The Nelder-Mead
        # polish below is GRADIENT-FREE, and on the frontier's very flat sigma_u ridge it walks
        # away from a correct optimum. MEASURED on a cost-frontier sample (500 rows): BFGS
        # reached [.948254, .478241, -2.223956, -.712176] -- Stata's e(b) to every digit -- with
        # success=False; the polish moved off it and the information matrix came back indefinite,
        # surfacing as 'negative variance'. Checking the gradient BEFORE polishing keeps a
        # converged result instead of improving it into a saddle.
        if not converged and best < 1e12:
            converged = _gradient_infinity_norm(negative, theta) < _GRADIENT_TOLERANCE
        if not converged and int(result.status) != 1:
            if _constraint_matrix is None:
                refined = optimize.minimize(
                    negative,
                    theta,
                    method="Nelder-Mead",
                    options={
                        "maxiter": max(4000, int(maxiter) * 8),
                        "xatol": 1e-11,
                        "fatol": 1e-13,
                    },
                )
                if float(refined.fun) <= best:
                    theta = np.asarray(refined.x, dtype=float)
                    best = float(refined.fun)
                    converged = bool(refined.success)
            else:
                # THE POLISH MUST STAY INSIDE THE FEASIBLE SET. Minimising over all parameters walks
                # straight off `R theta = r` and the constrained fit then reports the UNCONSTRAINED
                # optimum -- measured: `theta` was correct at [1.004409, 1.0, ...] before this block
                # and [1.036556, 0.793486, ...] after it.
                from westata.estimators._constraints import (
                    null_space as _ns,
                    particular_solution as _ps,
                )

                _pb = _ns(_constraint_matrix)
                _po = _ps(_constraint_matrix, _constraint_rhs)
                if _pb.shape[1] > 0:
                    _reduced_best = _pb.T @ (np.asarray(theta, dtype=float) - _po)

                    def _polish_objective(vector: "np.ndarray") -> float:
                        return negative(_po + _pb @ np.asarray(vector, dtype=float))

                    refined = optimize.minimize(
                        _polish_objective,
                        _reduced_best,
                        method="Nelder-Mead",
                        options={
                            "maxiter": max(4000, int(maxiter) * 8),
                            "xatol": 1e-11,
                            "fatol": 1e-13,
                        },
                    )
                    if float(refined.fun) <= best:
                        theta = _po + _pb @ np.asarray(refined.x, dtype=float)
                        best = float(refined.fun)
                        converged = bool(refined.success)
        if not converged and best < 1e12:
            converged = _gradient_infinity_norm(negative, theta) < _GRADIENT_TOLERANCE

        _warn_or_raise(
            converged,
            f"frontier: the optimiser did not converge "
            f"({getattr(result, 'message', '')})",
            strict,
        )

        sigma2_v = math.exp(theta[k])
        sigma2_u = math.exp(theta[k + 1])
        sigma2 = sigma2_v + sigma2_u
        sigma_u = math.sqrt(sigma2_u)
        sigma_v = math.sqrt(sigma2_v)
        lam = sigma_u / sigma_v

        beta = theta[:k]
        residual = y - X @ beta
        if newton is not None:
            hessian = _frontier_information(theta, y, X, exponential)
        elif _pweights is not None and not scalar_exponential:
            # The bread must be the observed information of the WEIGHTED likelihood, because the
            # meat below uses weighted scores. Using the unweighted bread left every SE ~4x too
            # large (x1 .1690 against Stata's .0435) even though the point estimates were exact.
            def weighted_negative(point: np.ndarray) -> float:
                rows = frontier_loglike_obs(point, y, X, cost=cost)
                if not np.all(np.isfinite(rows)):
                    return 1e12
                return -float(np.sum(_pweights * rows))

            hessian = _numerical_hessian(weighted_negative, theta)
        else:
            if tnormal or _het_u is not None or _het_v is not None:
                # The tnormal path has no analytic gradient (see `gradient_of_negative`), so the
                # numerical Hessian must differentiate the objective itself rather than a
                # gradient that returns four entries for a five-parameter model.
                hessian = _numerical_hessian(negative, theta)
            else:
                hessian = _numerical_hessian(
                    negative, theta, gradient=gradient_of_negative
                )
        try:
            if _constraint_matrix is not None:
                # A CONSTRAINED DIRECTION IS NOT ESTIMATED, so its variance is exactly zero and its
                # whole covariance row/column vanishes -- the same contract `nl` follows. Projecting
                # the information onto the constraint's null space and mapping back produces that
                # structurally rather than by zeroing entries afterwards.
                from westata.estimators._constraints import null_space as _null_space

                _b = _null_space(_constraint_matrix)
                # The information of the FREE directions is `B' H B`. MEASURED: using `H @ B` for the
                # left factor instead made the whole constrained row vanish, while Stata reports
                # NON-ZERO cross terms there (0.0012865667718180932 on [0,1] for `[y]x1 = 1`). The
                # constrained direction itself still has exactly zero variance, which is the part
                # Stata prints as `0  (omitted)`.
                _free_information = _b.T @ hessian @ _b
                try:
                    _free_inverse = np.linalg.inv(_free_information)
                except np.linalg.LinAlgError:
                    _free_inverse = np.linalg.pinv(_free_information)
                covariance = _b @ _free_inverse @ _b.T
            else:
                covariance = np.linalg.inv(hessian)
        except np.linalg.LinAlgError:
            # A singular Hessian whose diagonal is still non-negative is a
            # flat direction, not a saddle: fall back to the pseudo-inverse,
            # which reports zero variance along it instead of inventing a value.
            if np.any(np.diag(hessian) < 0):
                raise ConvergenceError(
                    "frontier: the observed information is not positive definite; "
                    "the estimates are not a maximum (try different starting values)"
                ) from None
            covariance = np.linalg.pinv(hessian)
        if not np.all(np.isfinite(covariance)):
            raise ConvergenceError(
                "frontier: the observed information is not finite; the model is "
                "likely not identified (check for collinear regressors)"
            )
        if np.any(np.diag(covariance) < 0):
            raise ConvergenceError(
                "frontier: the observed information yields a negative variance; the "
                "estimates are not a maximum (try different starting values)"
            )

        if _canonical == "opg":
            # OPG IS THE INVERSE OF THE OUTER PRODUCT OF GRADIENTS -- NOT a sandwich around it. Same
            # finding as the discrete family and the limited-dependent family; the third family to
            # fall to the same rule.
            #
            # MEASURED on StataNow 19.5 (`frontier y x`, 300 rows, order (_cons, x, /lnsig2v,
            # /lnsig2u), Stata prints (x, _cons, /lnsig2v, /lnsig2u)):
            #   oim     0.0217987   0.06796999  0.23884568  0.47540223
            #   robust  0.02104925  0.06367655  0.22451275  0.4504446
            #   opg     0.02277277  0.07282865  0.25501287  0.50411259
            # `inv(S'S)` reproduces the opg column; a sandwich of the same scores would give the
            # robust one. `hc2`/`gnr` are NOT offered here -- Stata rejects them with r(198).
            scores = score_rows(theta, y, X, cost=cost)
            if _pweights is not None:
                scores = scores * _pweights[:, None]
            try:
                covariance = np.linalg.inv(scores.T @ scores)
            except np.linalg.LinAlgError:
                raise ConsistencyError(
                    "frontier: vce(opg) needs the inverse of the outer product of gradients, and "
                    "that matrix is singular here; a regressor is probably collinear"
                ) from None
            covariance = (covariance + covariance.T) / 2.0

        if _canonical in ("robust", "cluster"):
            # FACTORS MEASURED against Stata (error.md #39 -- every command so far has differed):
            #   robust   n/(n-1)
            #   cluster  G/(G-1) ALONE   (G/(G-1)*n/(n-1) is 0.12% off; CR1 is 0.5% off)
            # Verified: robust reproduces [.0298005 .0345728 .1063992 .27592 .3133088] and cluster
            # [.0404621 .0249634 .0780811 .2102185 .1891162] to every printed digit.
            scores = score_rows(theta, y, X, cost=cost)
            if _pweights is not None:
                # A sampling weight multiplies each observation's contribution to the meat.
                scores = scores * _pweights[:, None]
            if _canonical == "cluster":
                meat = np.zeros((theta.size, theta.size))
                for value in np.unique(_groups):
                    block = scores[_groups == value].sum(axis=0)
                    meat += np.outer(block, block)
                count = int(np.unique(_groups).size)
                factor = count / (count - 1.0) if count > 1 else 1.0
            else:
                meat = scores.T @ scores
                factor = n / (n - 1.0)
            covariance = covariance @ meat @ covariance * factor

        llf = -negative(theta)
        # OLS (sigma_u = 0) log-likelihood, needed for Stata's boundary LR test.
        rss_ols = float(residual0 @ residual0)
        ll_ols = (
            -0.5 * n * (math.log(2.0 * math.pi) + math.log(rss_ols / n) + 1.0)
        )
        lr_chi2 = 2.0 * (llf - ll_ols)

        slopes = slice(1 if has_constant else 0, k)
        slope_params = beta[slopes]
        slope_cov = covariance[slopes, slopes]
        try:
            wald = float(slope_params @ np.linalg.solve(slope_cov, slope_params))
        except np.linalg.LinAlgError:
            wald = float("nan")
        wald_df = k - (1 if has_constant else 0)

        e: dict[str, Any] = {
            "N": n,
            "df_m": wald_df,
            "df_r": float(n - k),
            "rank": k + 2,
            # ``e(title)``: measured from ``frontier y x1`` -- "Stoc. frontier
            # normal/half-normal model". The distribution is named in the banner and this
            # class implements the half-normal one only, so the string is fixed rather
            # than interpolated from a parameter with a single legal value.
            "title": "Stoc. frontier normal/half-normal model",
            # ``e(depvar)`` heads the coefficient table's row-name column.
            "depvar": str(getattr(self, "_response_name", "") or ""),
            "ll": llf,
            "ll_0": ll_ols,
            "chi2": wald,
            "chi2type": "Wald",
            "p": float(stats.chi2.sf(wald, wald_df)) if wald_df > 0 else float("nan"),
            "lr_chi2": lr_chi2,
            # Stata's test is one-sided at the sigma_u = 0 boundary: chibar2(01).
            "p_lr": float(0.5 * stats.chi2.sf(lr_chi2, 1.0)),
            "sigma_u": sigma_u,
            "sigma_v": sigma_v,
            "sigma2_u": sigma2_u,
            "sigma2_v": sigma2_v,
            "sigma2": sigma2,
            "lambda": lam,
            "gamma": sigma2_u / sigma2,
            "distribution": self._distribution,
            "converged": int(converged),
            "cmd": self._stata_command,
            "cmdline": "frontier " + " ".join(self._param_names),
        }
        # e(vce)/e(vcetype): Stata posts both on `frontier`. MEASURED on StataNow 19.5:
        #   frontier y x              -> e(vce)="oim"
        #   frontier y x, vce(robust) -> e(vce)="robust", e(vcetype)="Robust"
        #   frontier y x, vce(opg)    -> e(vce)="opg",    e(vcetype)="Robust"
        # Neither macro was published before, so a caller could not tell which variance
        # estimator had been used -- the same class of omission as a capability flag with no
        # implementation behind it.
        # `vce(jackknife)` AND `vce(bootstrap)` ARE RESAMPLING ESTIMATORS, evaluated by REFITTING on
        # the item-deleted / resampled samples. MEASURED on StataNow 19.5 (300 rows, exponential
        # frontier): the analytic SE on x is .0288053 and `vce(jackknife)` gives .0303572, with the
        # SAME point estimate .5437095 -- the option changes only the variance, exactly as it does
        # for `areg` and `regress`.
        if _canonical in ("jackknife", "bootstrap"):
            _n = int(y.size)
            _replicates = []
            _generator = np.random.default_rng(123456789)
            _samples = []
            if _canonical == "jackknife":
                for _drop in range(_n):
                    _keep = np.ones(_n, dtype=bool)
                    _keep[_drop] = False
                    _samples.append(_keep)
            else:
                for _ in range(max(_n, 200)):
                    _samples.append(_generator.integers(0, _n, _n))
            for _index in _samples:
                try:
                    _sub = Frontier(
                        y[_index],
                        X[_index],
                        param_names=self._param_names,
                        distribution=self._distribution,
                        cost=cost,
                        uhet=self._uhet,
                        vhet=self._vhet,
                        cm=self._cm,
                    )
                    _refit = _sub.fit(cov_type="nonrobust", maxiter=maxiter)
                    _replicates.append(np.asarray(_refit.params, dtype=float)[: len(theta)])
                except Exception:
                    continue
            if len(_replicates) > 1:
                _stack = np.vstack(_replicates)
                if _canonical == "jackknife":
                    # Tukey's formula: (n-1)/n * sum (theta_i - mean)^2
                    _centred = _stack - _stack.mean(axis=0)
                    _scale = (_n - 1.0) / _n
                else:
                    _centred = _stack - _stack.mean(axis=0)
                    _scale = 1.0
                covariance = _scale * (_centred.T @ _centred)
        e["vce"] = "oim" if _canonical == "nonrobust" else _canonical
        e["vcetype"] = "" if _canonical == "nonrobust" else "Robust"

        return StataResults(
            params=theta,
            # `distribution(tnormal)` is parameterised DIFFERENTLY: `fron_tn2.ado` reports a location
            # block (`/mu`), the total variance as `ln(sigma_s^2)`, and gamma as its inverse logit --
            # not the half-normal pair `/lnsig2v` and `/lnsig2u`. Stata prints exactly these three.
            param_names=list(self._param_names) + (
                ["/mu", "/lnsigma2", "/lgtgamma"]
            if tnormal and _het_cm is None
                else _heteroskedastic_names(self, _het_u, _het_v, _het_cm)
            ),
            cov=covariance,
            resid=residual,
            fittedvalues=X @ beta,
            nobs=n,
            df_resid=float(n - k),
            df_model=float(wald_df),
            dist="z",
            model_name=self._stata_command,
            cov_type=requested,
            e=e,
            design_matrix=(X, list(self._param_names)),
            model_data=self._model_data,
        )


def _normalize_distribution(distribution: Any) -> str:
    """Validate the frontier's inefficiency distribution."""

    normalized = str(distribution).strip().lower().replace("-", "").replace("_", "")
    # STATA'S SPELLINGS: `frontier.sthlp:147-153` writes hnormal / exponential / tnormal, while this package's
    # canonical names are halfnormal / exponential / truncatednormal. MEASURED on StataNow 19.5 (400 rows):
    # `frontier y x1 x2, distribution(hnormal)` and the default `frontier y x1 x2` return the SAME e(b) to every
    # digit -- 0.52181577, 0.29908662, 1.05464565, -2.56882151, -1.07624334 -- so this is an alias, not a model.
    if normalized in ("halfnormal", "hnormal"):
        return "halfnormal"
    if normalized == "exponential":
        return "exponential"
    if normalized == "tnormal":
        return "tnormal"
    raise UnsupportedError(
        f"frontier: distribution={distribution!r} is not implemented; supported values "
        "are 'halfnormal' (Stata's 'hnormal') and 'exponential'. Stata's third option, "
        "'tnormal', is a different model: it adds a location parameter for the inefficiency "
        "distribution, so it needs its own likelihood rather than a flag."
    )
