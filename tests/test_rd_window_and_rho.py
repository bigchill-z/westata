"""StataNow 19.5 MP, rdlocrand 3.0. Data transferred as doubles via PyStata.

rdwinselect x y, nwindows(3) approximate
rdwinselect x y, nwindows(3) p(1)
rdwinselect x y, nwindows(3) p(2)
rdwinselect x y, nwindows(3) approximate statistic(ranksum)
rdwinselect x y, nwindows(3) approximate statistic(ksmirnov)
rdrobust y x, bwselect(msetwo) rho(.5)
rdrobust y x, bwselect(msetwo) rho(.5) covs(z)
"""

import numpy as np
import pytest

import westata as ws

x = np.arange(-250, 250) + 0.5
y = np.sin(x * 1.7) + np.cos(x * 0.27) + 0.002 * x + 0.4 * (x > 0)
z = np.cos(x * 0.64) + 0.001 * x


@pytest.mark.parametrize("order,statistic,expected,index", [
    (0, "diffmeans", [0.182534264368502, 0.25083130509488, 0.073611872252356], 1),
    (1, "diffmeans", [0.231941055913851, 0.120096624208089, 0.410265589210843], 0),
    (2, "diffmeans", [0.140481834697861, 0.336202414163577, 0.153186200295274], None),
    (0, "ranksum", [0.28991845394257, 0.309528128602867, 0.123108814958437], 1),
    (0, "ksmirnov", [0.759097838420412, 0.375206549871839, 0.172476270330561], 2),
])
def test_window_stata_results(order, statistic, expected, index):
    for seed in (1, 2):
        fit = ws.rdwinselect(x, covariates=y, windows=3, order=order, statistic=statistic,
                             approximate=order == 0, reps=seed * 10, seed=seed)
        np.testing.assert_allclose(fit.balance_pvalues, expected, atol=1e-10, rtol=0)
        assert fit.to_dict()["recommended_index"] == index


@pytest.mark.parametrize("approximate", [True, False])
def test_complete_cases(approximate):
    running = x.copy()
    data = np.column_stack([y, z])
    running[[240, 245]] = np.nan
    data[[245, 252], 1] = np.nan
    valid = np.isfinite(running) & np.isfinite(data).all(axis=1)
    opts = dict(approximate=approximate, seed=1, reps=30, windows=3)
    actual = ws.rdwinselect(running, covariates=data, **opts)
    expected = ws.rdwinselect(x[valid], covariates=data[valid], **opts)
    assert actual.to_dict() == expected.to_dict()
    if approximate:
        # rdwinselect x y z, nwindows(3) approximate after introducing the same missing rows.
        assert actual.counts_left == [10, 15, 20]
        assert actual.counts_right == [11, 16, 21]
        np.testing.assert_allclose(
            actual.balance_pvalues, [0.345955177782794, 0.149215818718265, 0.213911562460092],
            rtol=1e-10,
        )


@pytest.mark.parametrize("covs,h,tau,bc,se,rb", [
    (None, [100.45557019424217, 82.00579966848962], 0.49383536545105067,
     0.5042279645800783, 0.31339096047287673, 0.34755235236396614),
    (z, [100.43326780459233, 82.00643899749925], 0.49378065865653264,
     0.5041530903388989, 0.31336407048580117, 0.3475216069193205),
])
def test_asymmetric_rho(covs, h, tau, bc, se, rb):
    fit = ws.RDRobust(y, x, covs=covs, bwselect="msetwo", rho=0.5).fit()
    np.testing.assert_allclose([fit.bandwidth_left, fit.bandwidth_right], h, rtol=1e-9)
    np.testing.assert_allclose([fit.bias_bandwidth_left, fit.bias_bandwidth_right],
                               np.array(h) * 2, rtol=1e-9)
    np.testing.assert_allclose([fit.tau, fit.tau_bc, fit.se, fit.se_tau_rb],
                               [tau, bc, se, rb], rtol=1e-9)


def test_no_covariates_omits_balance_and_recommendation():
    # rdwinselect x, nwindows(3) approximate: r(results)[.,1] and r(w_right) missing.
    fit = ws.rdwinselect(x, windows=3, approximate=True)
    assert np.isnan(fit.balance_pvalues).all()
    assert fit.recommended is None
    assert fit.counts_left == [10, 15, 20]


@pytest.mark.parametrize("approximate", [True, False])
@pytest.mark.parametrize("statistic", ["diffmeans", "ksmirnov", "ranksum"])
def test_all_covariates_use_the_same_draws(approximate, statistic):
    options = dict(approximate=approximate, windows=3, reps=39, seed=9, statistic=statistic)
    combined = ws.rdwinselect(x, covariates=np.column_stack((z, y)), **options)
    individual = [ws.rdwinselect(x, covariates=v, **options).balance_pvalues for v in (y, z)]
    np.testing.assert_allclose(combined.balance_pvalues, np.min(individual, axis=0))


def test_input_alignment_and_identification_errors():
    with pytest.raises(ValueError, match="one row"):
        ws.rdwinselect(x, covariates=y[:-1])
    with pytest.raises(ValueError, match="both sides"):
        ws.rdwinselect(x, covariates=np.full_like(y, np.nan))
    with pytest.raises(ValueError, match="requires diffmeans"):
        ws.rdwinselect(x, covariates=y, order=1, statistic="ranksum")
    with pytest.raises(ValueError, match="too few observations"):
        ws.rdwinselect(x, covariates=y, order=10)
    with pytest.raises(ValueError, match="rho"):
        ws.RDRobust(y, x, rho=np.nan).fit()


def test_unsorted_scores_and_translated_cutoff():
    shuffled = np.random.default_rng(15).permutation(len(x))
    result = ws.rdwinselect(x[shuffled] + 5, cutoff=5, covariates=y[shuffled], windows=3, order=1)
    np.testing.assert_allclose(result.balance_pvalues,
                               [0.231941055913851, 0.120096624208089, 0.410265589210843])


def test_large_binomial_window_is_finite():
    scores = np.arange(3000) - 1499.5
    fit = ws.rdwinselect(scores, obsmin=1200, windows=1)
    assert fit.binomial_pvalues == [1.0]
