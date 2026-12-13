"""StataNow 19.5 MP: tsset t, then varsoc y1 y2, maxlag(3) on 120 double rows."""

import numpy as np

import westata as ws


def test_varsoc_all_orders_use_the_common_sample():
    values = np.random.default_rng(42).normal(size=(120, 2))
    table = ws.VAR(values, lags=1, trend="c").select_order(maxlags=3)
    # Stata r(stats), columns 6 through 9. A separate fit per lag changes rows 1 and 2.
    expected = [
        [0.6249303887725676, 5.205638286875511, 5.2248076637293455, 5.252854935333593],
        [0.6623174582991334, 5.263721352876471, 5.321229483437973, 5.4053712982507145],
        [0.6275997648895696, 5.209797324140932, 5.305644208410102, 5.445880566431338],
        [0.6476776889263751, 5.241105872506443, 5.375291510483281, 5.571622411713013],
    ]
    np.testing.assert_allclose(table[["FPE", "AIC", "HQIC", "BIC"]], expected, rtol=1e-12)
