"""Default Stata ML search for constant-mean Gaussian ARCH(1) and GARCH(1,1)."""

import numpy as np

from ._ts_ml import long_ar_residuals, maximize


def _start(data, garch):
    mean = data.mean()
    squared = (data - mean) ** 2
    if garch:
        # Monfort starting residuals from an auxiliary long AR regression.
        residual = long_ar_residuals(squared)
        if residual is None:
            return None
        tail = squared[-len(residual):]
        lagged = np.column_stack((tail[:-1], residual[:-1], np.ones(len(residual) - 1)))
        ar, ma, omega = np.linalg.lstsq(lagged, tail[1:], rcond=None)[0]
        terms = np.array([ar + ma, -ma])
    else:
        lagged = np.column_stack((squared[:-1], np.ones(len(data) - 1)))
        alpha, omega = np.linalg.lstsq(lagged, squared[1:], rcond=None)[0]
        terms = np.array([alpha])
    terms = np.maximum(terms, 0.01)
    if terms.sum() > 0.95:
        terms *= 0.95 / terms.sum()
    return np.round(np.r_[mean, omega if omega > 0 else 0.01, terms], 9)


def fit_first_order(data, garch, path, maxiter):
    """Return log-omega parameters, likelihood and OPG in natural coordinates."""
    def rows(params):
        if params[1] <= 0:
            return None
        theta = params.copy()
        theta[1] = np.log(params[1])
        residual = data - theta[0]
        h, _ = path(theta, residual, 1, False)
        if h is None:
            return None
        return -0.5 * (np.log(2 * np.pi * h) + residual**2 / h)

    solution = maximize(rows, _start(data, garch), maxiter)
    if solution is None:
        return None
    params, ll, cov, _ = solution
    params[1] = np.log(params[1])
    return params, ll, cov
