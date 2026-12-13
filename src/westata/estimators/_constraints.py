"""Shared restricted-maximum-likelihood machinery for Stata's `constraints()`.

MEASURED TARGET. `logit foreign price, constraints(price = 0)` must reproduce the intercept-only
logit exactly:

    b(_cons) = -0.8602012652   se = 0.2543330782   ll = -45.0332095570
    e(V)     = [[0, 0], [0, .06468531]]

which the formulas below reproduce to every printed digit (verified before this module was written).

THE MATHEMATICS. Maximise lnL(b) subject to Rb = r. Take a particular solution b0 = R'(RR')^-1 r and
an orthonormal null-space basis N of R, so every feasible point is b0 + N t. Maximising over the
lower-dimensional t and mapping back gives

    b          = b0 + N t_hat
    Var(b)     = N (N' I N)^-1 N'

where I is the observed information at b_hat. `Var(b)` is SINGULAR in the constrained directions,
which is precisely the zero row/column Stata prints for a fixed parameter -- so the zeros are a
consequence of the formula, not something to be patched in afterwards.
"""

from __future__ import annotations

from typing import Any, Callable, Sequence

import numpy as np

from westata.errors import ConsistencyError


def null_space(constraint: np.ndarray) -> np.ndarray:
    """Orthonormal basis of the null space of a linear constraint (no Stata equivalent).

    Returns an orthonormal basis of ``{v : constraint @ v = 0}``. This is the
    feasible-direction basis used to impose Stata's ``constraints()`` on a
    maximum-likelihood fit; it returns the identity when there are no
    constraints, so callers need no special case.

    Parameters
    ----------
    constraint : numpy.ndarray
        The constraint matrix ``R`` of ``R @ b = r`` (shape ``q x k``). An
        empty matrix yields the identity basis of the full parameter space.

    Returns
    -------
    numpy.ndarray
        An orthonormal basis of the null space (shape ``k x (k - rank)``),
        or the identity ``k x k`` when there are no constraints.

    See Also
    --------
    particular_solution : The minimum-norm point satisfying the constraints.
    restricted_fit : Full constrained maximum-likelihood fit.

    Notes
    -----
    Stata correspondence: implements the null-space step behind Stata's
    ``constraints()`` option (e.g. ``logit y x, constraints(1)``). The
    constrained-fit result built with this basis was measured against
    StataNow 19.5 on ``logit foreign price, constraints(price = 0)`` and
    reproduced the printed digits; see :func:`restricted_fit`.

    Examples
    --------
    Pseudocode (not executed)::

        N = null_space(R)   # Stata: constraint framework behind constraints()
        feasible_b = b0 + N @ t
    """

    constraint = np.atleast_2d(np.asarray(constraint, dtype=float))
    if constraint.size == 0 or constraint.shape[0] == 0:
        return np.eye(constraint.shape[1])
    _, singular, vt = np.linalg.svd(constraint)
    rank = int((singular > 1e-12).sum())
    return vt[rank:].T


def particular_solution(constraint: np.ndarray, rhs: np.ndarray) -> np.ndarray:
    """Minimum-norm point satisfying a linear constraint (no Stata equivalent).

    Parameters
    ----------
    constraint : numpy.ndarray
        The constraint matrix ``R`` of ``R @ b = r`` (shape ``q x k``).
    rhs : numpy.ndarray
        The right-hand side ``r`` (length ``q``).

    Returns
    -------
    numpy.ndarray
        The minimum-norm vector ``b`` satisfying ``constraint @ b = rhs``
        (length ``k``), or zeros when there are no constraints.

    See Also
    --------
    null_space : Basis of feasible directions added to this offset.

    Notes
    -----
    Stata correspondence: the particular solution ``b0 = R'(RR')^-1 r`` in
    Stata's ``constraints()`` optimisation. No separate numerical comparison
    applies to this helper alone; the assembled constrained fit is measured
    against StataNow 19.5 in :func:`restricted_fit`.

    Examples
    --------
    Pseudocode (not executed)::

        b0 = particular_solution(R, r)   # Stata: constraints(price = 0)
    """

    constraint = np.atleast_2d(np.asarray(constraint, dtype=float))
    rhs = np.asarray(rhs, dtype=float).reshape(-1)
    if constraint.size == 0 or constraint.shape[0] == 0:
        return np.zeros(constraint.shape[1])
    gram = constraint @ constraint.T
    try:
        solved = np.linalg.solve(gram, rhs)
    except np.linalg.LinAlgError:
        solved = np.linalg.pinv(gram) @ rhs
    return constraint.T @ solved


def restricted_fit(
    objective: Callable[[np.ndarray], float],
    start: np.ndarray,
    constraint: np.ndarray,
    rhs: np.ndarray,
    information: Callable[[np.ndarray], np.ndarray],
) -> tuple[np.ndarray, np.ndarray]:
    """Constrained maximum-likelihood fit subject to linear constraints (Stata ``constraints()``).

    Maximises ``objective`` subject to ``constraint @ b = rhs`` and returns
    ``(b, covariance)``. ``objective`` is the NEGATIVE log-likelihood
    (minimised). ``information`` maps a parameter vector to the observed
    information matrix of the UNRESTRICTED problem; it is projected onto the
    feasible directions, so the caller does not have to know about the
    restriction. The covariance is singular in the constrained directions,
    which gives the zero rows/columns Stata prints for fixed parameters.

    Parameters
    ----------
    objective : callable
        Maps a parameter vector to the negative log-likelihood to minimise.
    start : numpy.ndarray
        Starting parameter vector for the optimisation.
    constraint : numpy.ndarray
        Constraint matrix ``R`` of ``R @ b = r`` (shape ``q x k``).
    rhs : numpy.ndarray
        Right-hand side ``r`` (length ``q``); must match the row count of
        ``constraint``.
    information : callable
        Maps a parameter vector to the observed information matrix of the
        UNRESTRICTED problem, projected onto feasible directions internally.

    Returns
    -------
    b : numpy.ndarray
        The constrained parameter estimate (length ``k``).
    covariance : numpy.ndarray
        The covariance matrix (shape ``k x k``), singular in constrained
        directions (zero row/column for a fixed parameter).

    Raises
    ------
    ConsistencyError
        If ``constraint`` and ``rhs`` have incompatible sizes, or no feasible
        point with a finite likelihood can be found.

    See Also
    --------
    build_constraint : Turn user constraint specs into ``(R, r)``.
    null_space : Feasible-direction basis used internally.

    Notes
    -----
    Stata correspondence: implements Stata's ``constraints()`` option, e.g.
    ``logit foreign price, constraints(price = 0)``. The measured target
    reproduces the intercept-only logit exactly (``b(_cons) =
    -0.8602012652``, ``se = 0.2543330782``, ``ll = -45.0332095570``,
    ``e(V) = [[0, 0], [0, .06468531]]``) against StataNow 19.5, verified
    before this module was written. Multi-start plus a deterministic scatter
    guards against degenerate ``-inf`` basins (e.g. ``constraints(price =
    mpg)``), since a single BFGS run could otherwise win with a non-result.

    Examples
    --------
    Pseudocode (not executed)::

        R, r = build_constraint(["price = 0"], ["_cons", "price"])
        b, V = restricted_fit(neg_ll, start, R, r, info)
        # Stata: logit foreign price, constraints(price = 0)
    """

    from scipy import optimize

    constraint = np.atleast_2d(np.asarray(constraint, dtype=float))
    rhs = np.asarray(rhs, dtype=float).reshape(-1)
    if constraint.shape[0] != rhs.size:
        raise ConsistencyError(
            f"constraints(): {constraint.shape[0]} row(s) but {rhs.size} right-hand side value(s)"
        )

    offset = particular_solution(constraint, rhs)
    basis = null_space(constraint)
    if basis.shape[1] == 0:
        # Every direction is constrained: nothing to estimate, the covariance is all zeros.
        return offset, np.zeros((offset.size, offset.size))

    # MULTI-START. A single BFGS run from the unrestricted solution can walk into a degenerate region
    # where the likelihood is -inf and return that point as if it were an answer -- measured on
    # `logit foreign price mpg, constraints(price = mpg)`, where it produced ll = -inf while Stata's
    # solution has ll = -44.9443611. Several starts plus "keep the highest finite likelihood" makes a
    # failed run unable to win.
    def reduced_objective(t: "np.ndarray") -> float:
        value = float(objective(offset + basis @ np.asarray(t, dtype=float)))
        return value if np.isfinite(value) else np.inf

    reduced_start = basis.T @ (np.asarray(start, dtype=float) - offset)
    starts = [reduced_start, np.zeros(basis.shape[1])]
    # SPREAD STARTS. MEASURED need: `heckman ..., constraints(select:z = 0)` has at least two basins
    # -- the unrestricted neighbourhood gives ll = -955.787 while Stata's solution has ll = -767.169.
    # Three uniform perturbations did not reach it, so add a displacement along EACH reduced
    # coordinate, plus a fixed-seed scatter so the search is reproducible.
    width = basis.shape[1]
    for scale in (1e-3, 1e-1, 1.0):
        starts.append(np.full(width, scale))
    scale_of = np.maximum(np.abs(reduced_start) + 1.0, 1.0)
    for axis in range(min(width, 6)):
        for direction in (1.0, -1.0):
            candidate = reduced_start.copy()
            candidate[axis] += direction * 2.0 * scale_of[axis]
            starts.append(candidate)
    scatter = np.random.default_rng(20261201)
    for _ in range(4):
        starts.append(reduced_start + scatter.normal(scale=1.0, size=width) * scale_of)

    best_value = np.inf
    best_point: "np.ndarray | None" = None
    for start_reduced in starts:
        attempt = optimize.minimize(
            reduced_objective,
            np.asarray(start_reduced, dtype=float),
            method="BFGS",
            options={"gtol": 1e-10, "maxiter": 5000},
        )
        candidate = np.asarray(attempt.x, dtype=float).reshape(-1)
        value = float(reduced_objective(candidate))
        if np.isfinite(value) and value < best_value:
            best_value = value
            best_point = candidate
    if best_point is None:
        raise ConsistencyError(
            "constraints(): no feasible point with a finite likelihood could be found; the "
            "restrictions may be incompatible with the model"
        )

    # POLISH. BFGS stops on precision loss before reaching the optimum: measured on
    # `logit foreign price mpg, constraints(price = mpg)` it left the intercept at -1.084499 where
    # Stata prints -1.084374, and a derivative-free step from there reaches -1.0843737. Every other
    # ML family in this package does the same thing for the same reason.
    polished = optimize.minimize(
        reduced_objective,
        best_point,
        method="Nelder-Mead",
        options={"xatol": 1e-13, "fatol": 1e-13, "maxiter": 40000},
    )
    polished_point = np.asarray(polished.x, dtype=float).reshape(-1)
    polished_value = float(reduced_objective(polished_point))
    if np.isfinite(polished_value) and polished_value <= best_value:
        best_point = polished_point
        best_value = polished_value

    estimate = offset + basis @ best_point

    information_t = basis.T @ np.asarray(information(estimate), dtype=float) @ basis
    try:
        covariance_t = np.linalg.inv(information_t)
    except np.linalg.LinAlgError:
        covariance_t = np.linalg.pinv(information_t)
    covariance = basis @ covariance_t @ basis.T
    return estimate, covariance


def build_constraint(
    specs: Sequence[Any],
    names: Sequence[str],
) -> tuple[np.ndarray, np.ndarray]:
    """Turn user constraint specifications into ``(R, r)`` (Stata ``constraints()``).

    A spec is ``"name = value"``, ``"a = b"`` (two coefficient names), or an
    explicit ``(row_mapping, rhs)`` pair. Name resolution reuses
    :func:`westata.postestimation.tests.resolve_names`, so wildcards behave
    exactly as they do in Stata's ``test``/``lincom``.

    Parameters
    ----------
    specs : sequence of str or tuple
        Constraint specifications. Each is a string ``"name = value"``, a
        string ``"a = b"`` naming two coefficients, or an explicit
        ``(row_mapping, rhs)`` pair where ``row_mapping`` maps parameter
        positions to weights.
    names : sequence of str
        Parameter names used to resolve coefficient names (and wildcards) in
        the string specs.

    Returns
    -------
    R : numpy.ndarray
        The constraint matrix (shape ``q x k``), one row per spec.
    r : numpy.ndarray
        The right-hand-side values (length ``q``).

    Raises
    ------
    ConsistencyError
        If a spec lacks ``=``, names no coefficient, or is otherwise invalid.

    See Also
    --------
    restricted_fit : Fit a model subject to the built constraints.

    Notes
    -----
    Stata correspondence: builds the ``R``/``r`` matrices for Stata's
    ``constraints()`` syntax; name resolution matches ``test``/``lincom``.
    The resulting constrained fit is measured against StataNow 19.5 in
    :func:`restricted_fit` (``logit foreign price, constraints(price = 0)``);
    no independent comparison is made for name parsing alone.

    Examples
    --------
    Pseudocode (not executed)::

        R, r = build_constraint(["foreign = 0"], ["_cons", "foreign"])
        # Stata: constraint 1 foreign = 0
    """

    from westata.postestimation.tests import resolve_names

    names = [str(name) for name in names]
    rows: list[dict[int, float]] = []
    values: list[float] = []
    for spec in specs:
        if isinstance(spec, tuple) and len(spec) == 2 and isinstance(spec[0], dict):
            rows.append({int(k): float(v) for k, v in spec[0].items()})
            values.append(float(spec[1]))
            continue
        text = str(spec)
        if "=" not in text:
            raise ConsistencyError(
                f"constraints(): each constraint must contain '=', got {spec!r}"
            )
        left, right = text.split("=", 1)
        left, right = left.strip(), right.strip()
        row: dict[int, float] = {}
        rhs = 0.0
        for sign, side in ((1.0, left), (-1.0, right)):
            if not side:
                continue
            try:
                number = float(side)
            except ValueError:
                for position in resolve_names([side], names):
                    row[position] = row.get(position, 0.0) + sign
            else:
                rhs -= sign * number
        if not row:
            raise ConsistencyError(
                f"constraints(): {spec!r} names no coefficient, so it is not a constraint on the model"
            )
        rows.append(row)
        values.append(rhs)

    positions = len(names)
    R = np.zeros((len(rows), positions), dtype=float)
    for index, row in enumerate(rows):
        for position, weight in row.items():
            R[index, position] = weight
    return R, np.asarray(values, dtype=float)
