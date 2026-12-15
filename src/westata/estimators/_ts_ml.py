"""Bracketed ML derivatives and alternating BHHH/BFGS for time series."""

import numpy as np


def long_ar_residuals(data):
    """Whiten the series with the auxiliary AR regression used for MA starts."""
    order = next((k + 1 for k in range(30, 0, -5) if len(data) - k - 1 > 2 * k), None)
    if order is None:
        return None
    windows = np.lib.stride_tricks.sliding_window_view(data, order + 1)
    design = np.column_stack((windows[:, :-1], np.ones(len(windows))))
    return windows[:, -1] - design @ np.linalg.lstsq(design, windows[:, -1], rcond=None)[0]


def _scores(rows, params, ll, scales):
    """Bracket a likelihood change of 1e-8 to 1e-7 before central differencing."""
    columns = []
    for j, value in enumerate(params):
        unit = 0.001 * (abs(value) + 0.001)
        points = [(0.0, 0.0)]
        for attempt in range(22):
            delta = np.zeros_like(params)
            # ml_adjs evaluates the perturbation in single precision.
            delta[j] = float(np.float32(unit * scales[j]))
            minus = rows(params - delta)
            if minus is None or delta[j] == 0:
                return None
            change = abs(ll - minus.sum()) / abs(ll)
            if 1e-8 <= change <= 1e-7:
                plus = rows(params + delta)
                if plus is None:
                    return None
                columns.append((plus - minus) / (2 * delta[j]))
                break
            if attempt < 2:
                points.insert(0, (scales[j], change))
            else:
                points[attempt % 3] = (scales[j], change)
            if attempt == 0:
                scales[j] *= 3 if change < 1e-8 else 1 / 3
                continue
            # Interpolate the midpoint of the bracket from three probes.
            x, y = np.array(points[:3]).T
            constant, linear, quadratic = np.linalg.solve(
                np.column_stack((np.ones(3), x, x**2)), y
            )
            target = 5.5e-8
            disc = linear**2 - 4 * quadratic * (constant - target)
            step = (-linear + np.sqrt(disc)) / (2 * quadratic) if disc >= 0 and quadratic else -1
            if step <= 0 and y[2] != y[0]:
                step = x[0] + (target - y[0]) * (x[2] - x[0]) / (y[2] - y[0])
            scales[j] = step if step > 0 else x.max() / 3
        else:
            return None
    return np.column_stack(columns)


def maximize(rows, params, maxiter):
    """Return the ML stopping point, likelihood, OPG covariance and iteration count."""
    def likelihood(params):
        values = rows(params)
        return -np.inf if values is None else values.sum()

    if params is None:
        return None
    scales = np.ones_like(params)
    identity = np.eye(len(params))
    ll = likelihood(params)
    small_change = False
    for iteration in range(maxiter + 1):
        if not np.isfinite(ll) or ll == 0:
            return None
        scores = _scores(rows, params, ll, scales)
        if scores is None:
            return None
        gradient = scores.sum(axis=0)
        # Five BHHH steps alternate with ten inverse BFGS updates.
        if iteration % 15 < 5:
            inverse = np.linalg.inv(scores.T @ scores)
        else:
            diff = previous_gradient - gradient
            curvature = diff @ displacement
            if curvature <= 0:
                return None
            transform = identity - np.outer(displacement, diff) / curvature
            inverse = transform @ inverse @ transform.T + np.outer(displacement, displacement) / curvature
        direction = inverse @ gradient
        if small_change and 0 <= gradient @ direction <= 1e-5:
            return params, ll, np.linalg.inv(scores.T @ scores), iteration
        if iteration == maxiter:
            return None
        value = likelihood(params + direction)
        for halvings in range(20):
            if value >= ll:
                break
            direction *= 0.5
            value = likelihood(params + direction)
        else:
            return None
        if halvings == 0:
            increment = direction / 8
            for _ in range(8):
                trial = likelihood(params + direction + increment)
                if trial <= value:
                    break
                direction += increment
                value = trial
                increment *= 2
        small_change = (
            abs(value - ll) <= 1e-7 * (1 + abs(ll))
            or np.max(np.abs(direction) / (1 + np.abs(params))) <= 1e-6
        )
        displacement, previous_gradient = direction, gradient
        params, ll = params + direction, value
    return None
