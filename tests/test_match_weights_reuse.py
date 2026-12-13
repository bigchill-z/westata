"""Regression tests for matching diagnostics with repeated IDs and sparse matches."""

import numpy as np

import westata as ws
from westata.estimators.psmatch import PsmatchResults


def test_match_weight_blocks_preserve_fractional_shares():
    class Matches:
        nobs = 17000
        matched_ids = np.tile([1, 4, 2, 0], (nobs, 1))
        match_weights = PsmatchResults.match_weights

    sample = Matches()
    sample.matched_ids[0] = 0
    sample.matched_ids[-1] = [2, 4, 0, 0]
    expected = np.zeros(sample.nobs)
    expected[[0, 1, 3]] = (sample.nobs - 2) / 3
    expected[[1, 3]] += 0.5
    np.testing.assert_allclose(sample.match_weights, expected, rtol=1e-12)


def test_each_diagnostic_reads_weights_once():
    class Sample:
        treatment = np.tile([0, 1], 20)
        covariates = np.arange(40.0)[:, None]
        covariate_names = ["age"]
        calls = 0

        @property
        def match_weights(self):
            self.calls += 1
            return np.ones(40)

    sample = Sample()
    ws.tebalance_summarize(sample)
    assert sample.calls == 1
    ws.tebalance_density(sample, variable="age", plot=False)
    assert sample.calls == 2
