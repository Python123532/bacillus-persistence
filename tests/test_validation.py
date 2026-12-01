import numpy as np
import pandas as pd
import pytest
from src.pool import dl_pool
from src.equivalence import loss_rate
from src.validation.meta import pool, bayes_halfnormal, tau2_reml
from src.validation import simulation as sim
from src.validation.sensitivity import aicc_penalty_table, margin_table
from src.validation.holdout import bias_accuracy

# BCG vaccine trials (metafor dat.bcg), log risk ratios
BCG = np.array([[4, 119, 11, 128], [6, 300, 29, 274], [3, 228, 11, 209], [62, 13536, 248, 12619],
                [33, 5036, 47, 5761], [180, 1361, 372, 1079], [8, 2537, 10, 619], [505, 87886, 499, 87892],
                [29, 7470, 45, 7232], [17, 1699, 65, 1600], [186, 50448, 141, 27197], [5, 2493, 3, 2338],
                [27, 16886, 29, 17825]], float)


@pytest.fixture
def bcg():
    a, b, c, d = BCG.T
    yi = np.log((a / (a + b)) / (c / (c + d)))
    vi = 1 / a - 1 / (a + b) + 1 / c - 1 / (c + d)
    return yi, np.sqrt(vi)


def test_dl_matches_metafor(bcg):
    # metafor: rma(yi, vi, data=dat, method="DL") -> tau2 0.3088, estimate -0.7141, se 0.1787
    mu, lo, hi, tau2 = dl_pool(*bcg, level=0.95)
    assert tau2 == pytest.approx(0.3088, abs=1e-4)
    assert mu == pytest.approx(-0.7141, abs=1e-4)
    assert pool(*bcg, "dl", "wald", 0.95)["se_mu"] == pytest.approx(0.1787, abs=1e-4)


def test_dl_hk_interval(bcg):
    # rma(..., method="DL", test="knha"); cross-checked against statsmodels combine_effects (random effect wls)
    mu, lo, hi, tau2 = dl_pool(*bcg, level=0.95)
    assert lo == pytest.approx(-1.1078, abs=1e-4)
    assert hi == pytest.approx(-0.3204, abs=1e-4)


def test_reml_matches_metafor(bcg):
    # metafor default REML: tau2 0.3132, estimate -0.7145, se 0.1798
    r = pool(*bcg, "reml", "wald", 0.95)
    assert r["tau2"] == pytest.approx(0.3132, abs=1e-4)
    assert r["mu"] == pytest.approx(-0.7145, abs=1e-4)
    assert r["se_mu"] == pytest.approx(0.1798, abs=1e-4)


def test_mhk_never_narrower_than_hk():
    rng = np.random.default_rng(0)
    for _ in range(50):
        x, se = rng.normal(0, 1, 4), rng.uniform(0.1, 1, 4)
        hk, mhk = pool(x, se, "dl", "hk"), pool(x, se, "dl", "mhk")
        assert mhk["high"] - mhk["low"] >= hk["high"] - hk["low"] - 1e-12


def test_reml_zero_when_homogeneous():
    assert tau2_reml(np.array([1.0, 1.0, 1.0]), np.array([0.1, 0.2, 0.3])) == 0.0


def test_bayes_small_prior_approaches_fixed_effect():
    x, se = np.array([0.0, 1.0, 2.0]), np.array([0.5, 0.5, 0.5])
    r = bayes_halfnormal(x, se, 1e-3)
    half = 1.6449 * 0.5 / np.sqrt(3)
    assert r["low"] == pytest.approx(1 - half, abs=2e-3)
    assert r["high"] == pytest.approx(1 + half, abs=2e-3)


def test_bayes_width_grows_with_prior_scale():
    x, se = np.array([0.0, 1.0, 2.0, 0.5]), np.array([0.2, 0.3, 0.2, 0.4])
    w = [bayes_halfnormal(x, se, s)["high"] - bayes_halfnormal(x, se, s)["low"] for s in (0.1, 0.5, 2.0)]
    assert w[0] < w[1] < w[2]


def test_pool_batch_matches_dl_pool():
    rng = np.random.default_rng(1)
    X, SE = rng.normal(0, 1, (20, 4)), rng.uniform(0.1, 1, (20, 4))
    mu, lo, hi = sim.pool_batch(X, SE, "dl_hk")
    for r in range(20):
        ref = dl_pool(X[r], SE[r])
        assert (mu[r], lo[r], hi[r]) == pytest.approx(ref[:3])


def test_ols_batch_matches_loss_rate():
    t = np.array([0, 1, 2.5, 4, 6.0])
    Y = np.array([[5, 4.8, 4.7, 4.4, 4.3], [6, 6.1, 5.7, 5.9, 5.2]])
    loss, se = sim.ols_batch(t, Y)
    for r in range(2):
        l, low, high = loss_rate(t, Y[r], 0.90)
        assert loss[r] == pytest.approx(l)
        assert se[r] == pytest.approx((high - l) / 2.3533634, rel=1e-6)   # t(0.95, 3)


def test_simulation_known_answer_series_coverage():
    """Per-series OLS 90% intervals must cover the true loss ~90% of the time."""
    rng = np.random.default_rng(2)
    des = [{"study": "a", "t": np.array([0, 1, 2, 3.0]), "resid_sd": 0.2, "digitized": False},
           {"study": "b", "t": np.array([0, 2, 4.0]), "resid_sd": 0.3, "digitized": False}]
    _, _, cov = sim.simulate(des, 0.1, 0.0, 20000, rng)
    assert cov == pytest.approx(0.90, abs=0.01)


def test_aicc_penalty_values():
    t = aicc_penalty_table().set_index("n")
    assert t.loc[4, "extra_penalty_line_vs_constant"] == pytest.approx(12.0)
    assert t.loc[5, "extra_penalty_line_vs_constant"] == pytest.approx(20 / 3)
    assert t.loc[4, "rss_ratio_needed_for_line_dAICc_gt_4"] == pytest.approx(np.exp(4))


def test_margin_table():
    t = margin_table().set_index("margin_log10_per_wk")
    assert t.loc[0.1, "loss_pct_per_wk"] == pytest.approx(20.567, abs=1e-3)
    assert t.loc[0.1, "replenish_cfu_per_wk"] == pytest.approx(5.0657e8, rel=1e-4)


def test_bias_accuracy_perfect_prediction():
    t = np.array([0, 1, 2, 3.0])
    bf, af = bias_accuracy(t, 6 - 0.2 * t, 0.2)
    assert bf == pytest.approx(1) and af == pytest.approx(1)


def test_bias_accuracy_overpredicts_survival():
    t = np.array([0, 1, 2.0])
    bf, af = bias_accuracy(t, 6 - 0.5 * t, 0.2)     # true loss bigger than predicted
    assert bf > 1 and af == pytest.approx(bf)


def test_digitize_mc_sd0_reproduces_primary():
    from src.validation.digitize_mc import load_all, pooled_once
    ref = pd.read_csv("results/pooled.csv").set_index("stratum")
    out = pooled_once(load_all(), np.random.default_rng(0), 0.0)
    for stratum, (mu, lo, hi, v) in out.items():
        assert (mu, lo, hi) == pytest.approx(tuple(ref.loc[stratum, ["loss", "low", "high"]]))
        assert v == ref.loc[stratum, "verdict"]
