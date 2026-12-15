"""Optional integration test against the original Stata log beside the dataset."""

import os
import re
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from westata.cao_chen import cao_chen


def test_cao_chen_stata():
    folder = Path(os.environ.get("CAO_CHEN_DATA", "data"))
    log = folder / "cao_chen_replication.log"
    if not log.exists():
        pytest.skip("Set CAO_CHEN_DATA to the directory containing the Stata log and dta")
    data = pd.read_stata(folder / "cao_chen.dta", convert_categoricals=False)
    event, joint, models = cao_chen(data)
    assert "0.3714" in str(joint) and round(joint.statistic, 2) == 1.08
    blocks = log.read_text(errors="replace").split("HDFE Linear regression")[1:]
    assert len(blocks) == 6
    for fit, block in zip([event, *models.values()], blocks):
        assert fit.nobs == (137216 if fit is event else 140432)
        rows = re.findall(
            r"^\s*([\w.~]+)\s*\|\s+([-\d.]+)\s+([\d.]+)\s+[-\d.]+\s+\d\.\d{3}\s", block, re.M
        )
        assert len(rows) == len(fit.params)
        for name, b, se in rows:
            if "~" in name:
                name = next(
                    v
                    for v in fit.params.index
                    if v.endswith(name[-1]) and v.startswith(name.split("~")[0])
                )
            term = "c.canal#" + name if name.startswith("c.period") else name
            np.testing.assert_allclose(
                [fit.params[term], fit.bse[term]], [float(b), float(se)], atol=5.1e-8
            )
