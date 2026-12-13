"""Compare fixed RD and matching workloads on two source trees via PYTHONPATH.

Run with the same Python interpreter and dependencies in each checkout.
The peak is traced allocation during one call, excluding the input arrays.
"""

import json
from statistics import median
from time import perf_counter
import tracemalloc

import numpy as np

import westata as ws
from westata.estimators.psmatch import PsmatchResults


class Sample:
    nobs = 30_000
    treatment = np.tile([0, 1], nobs // 2)
    covariates = np.arange(nobs, dtype=float)[:, None]
    matched_ids = np.random.default_rng(1).integers(1, nobs + 1, (nobs, 4))
    match_weights = PsmatchResults.match_weights


def measure(task):
    task()
    samples = []
    for _ in range(5):
        start = perf_counter()
        task()
        samples.append(perf_counter() - start)
    tracemalloc.start()
    try:
        task()
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    return {"median_ms": round(median(samples) * 1000, 3), "peak_bytes": peak}


def main():
    scores = np.arange(100_000, dtype=float) - 50_000.5
    values = np.sin(scores)
    rng = np.random.default_rng(42)
    x = rng.uniform(-1, 1, 3000)
    y = np.sin(x * 10) + rng.normal(size=len(x))
    sample = Sample()
    tasks = {
        "tebalance": lambda: ws.tebalance_summarize(sample),
        "rdwinselect": lambda: ws.rdwinselect(
            scores, covariates=values, windows=5, approximate=True, seed=1
        ),
        "rdrobust": lambda: ws.RDRobust(y, x, bandwidth=0.6, bias_bandwidth=0.8).fit(),
    }
    print(json.dumps({name: measure(task) for name, task in tasks.items()}, indent=2))


if __name__ == "__main__":
    main()
