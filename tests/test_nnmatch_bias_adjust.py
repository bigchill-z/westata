"""StataNow 19.5 MP: teffects nnmatch (y a b) (t), biasadj(...)"""
import numpy as np
import pandas as pd
import pytest

import westata as ws


@pytest.fixture
def frame():
    rng = np.random.default_rng(812)
    a, b, z, u = rng.normal(size=(4, 140))
    t = (z + 0.5 * a > 0).astype(float)
    y = 2 * t + a + b**2 + u
    return pd.DataFrame(dict(y=y, t=t, a=a, b=b, z=z))


@pytest.mark.parametrize("columns,k,effect,estimate,se", [
    (["a", "b"], 1, "ate", 2.2436153131690273, 0.22262699180743187),
    (["a"], 1, "ate", 2.245146441533305, 0.22318658292619611),
    (["a", "b"], 1, "atet", 2.5279099109717436, 0.229926825596064),
    (["a", "b"], 3, "ate", 2.1968205843538793, 0.20466335760366297),
    (["b"], 3, "atet", 2.4543317171151147, 0.243925723196209),
    (["z"], 1, "ate", 3.784493166848848, 0.2371074808040354),
])
def test_bias_adjust_stata(frame, columns, k, effect, estimate, se):
    model = ws.NearestNeighbourMatching.from_variables(
        "y", "t", frame, covariates=["a", "b"], nneighbor=k, estimand=effect
    )
    result = model.fit(bias_adjust=columns)
    np.testing.assert_allclose([result.estimate, result.std_err], [estimate, se], rtol=1e-12)
    assert result.potential_outcomes["1"][0] - result.potential_outcomes["0"][0] == pytest.approx(estimate)


def test_bias_adjust_subset_and_frequency_weights(frame):
    sample = frame.iloc[::2]
    weights = np.arange(len(sample)) % 3 + 1
    model = ws.NearestNeighbourMatching.from_variables(
        "y", "t", frame, covariates=["a", "b"], subset=sample.index,
        weights=weights, weight_type="fweight",
    )
    result = model.fit(bias_adjust=["z"])
    expanded = sample.loc[sample.index.repeat(weights)]
    explicit = ws.NearestNeighbourMatching.from_variables(
        "y", "t", expanded, covariates=["a", "b"]
    ).fit(bias_adjust=expanded.z.to_numpy())
    assert result.estimate == pytest.approx(explicit.estimate)
    assert result.std_err == pytest.approx(explicit.std_err)


@pytest.mark.parametrize("bad", [[], ["unknown"], np.zeros(3), np.full(140, np.nan)])
def test_invalid_adjustment(frame, bad):
    model = ws.NearestNeighbourMatching.from_variables("y", "t", frame, covariates=["a", "b"])
    with pytest.raises(ws.ConsistencyError, match="bias_adjust"):
        model.fit(bias_adjust=bad)
