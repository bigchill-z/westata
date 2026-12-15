"""Normal selection terms used by limited dependent variable models."""

import numpy as np
from scipy.special import erfcx, ndtr


def inverse_mills(z: np.ndarray) -> np.ndarray:
    """Compute phi(z)/Phi(z) without dividing two vanishing tail probabilities."""
    z = np.asarray(z, dtype=float)
    result = np.empty_like(z)
    left = z < 0
    result[left] = np.sqrt(2 / np.pi) / erfcx(-z[left] / np.sqrt(2))
    right = z[~left]
    with np.errstate(over="ignore", under="ignore"):
        result[~left] = np.exp(-0.5 * right**2) / (np.sqrt(2 * np.pi) * ndtr(right))
    return result


def mills_excess(x: np.ndarray) -> np.ndarray:
    """M(-x) - x via Laplace's continued fraction for x >= 10."""
    rest = np.zeros_like(x)
    for k in range(16, 0, -1):
        rest = k / (x + rest)
    return rest


def mills_curvature(index: np.ndarray, ratio: np.ndarray) -> np.ndarray:
    """Negative derivative of the signed selection control, for either outcome."""
    # On untreated rows ratio = -M(-index). Reflect both inputs together.
    z = np.where(ratio < 0, -index, index)
    m = np.abs(ratio)
    gap = np.asarray(m + z)
    tail = z < -10
    if tail.any():
        # Laplace continued fraction M(-x) - x = 1/(x + 2/(x + 3/...)).
        # Sixteen levels give double precision for x >= 10 without subtracting x.
        gap[tail] = mills_excess(-z[tail])
    return m * gap
