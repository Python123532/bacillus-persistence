"""Simulation study of the H1 pipeline (ADEMP; Morris, White & Crowther 2019). Post-hoc; does not change H1.

Aims: bias, 90% coverage, and verdict probabilities (power) of the primary pipeline for the real designs.
Data-generating mechanism: for each primary series keep its time points (weeks) and study label.
  study loss theta_i = mu + tau * z_i;  y_jt = 5 - theta_i * t + sigma_j * e_jt,  e ~ N(0, 1)
  sigma_j = observed residual SD of series j, floored at SIGMA_FLOOR (plate-count precision),
  plus optional digitizing noise for digitized series (sd_dig, added in quadrature).
Estimand: mu (pooled loss, log10/week) and the verdict at margin 0.1.
Methods: per-series OLS slope -> inverse-variance within study -> DL + HK (primary); also DL + mHK, DL + Wald, REML + HK.
Performance: bias, empirical SE, coverage of the 90% interval, P(supported / inconclusive / rejected), with Monte Carlo SEs.
Known-answer check: per-series OLS 90% intervals must cover the true series loss 90% of the time.
"""
import os
import argparse
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from src.run_series import load_series
from src.validation.meta import tau2_reml

SEED = 20261130
MARGIN = 0.1
SIGMA_FLOOR = 0.1
MUS = (0.0, 0.05, 0.1, 0.3, 1.0)
OUT = "results/validation"
FIG = "figures/validation"


def is_digitized(path):
    with open(path) as f:
        return any(line.startswith("#") and "WebPlotDigitizer" in line for line in f)


def designs(stratum):
    man = pd.read_csv("data/series_manifest.csv", comment="#")
    per = pd.read_csv("results/per_series.csv").set_index("file")
    man = man[(man["stratum"] == stratum) & (man["role"] == "primary")]
    out = []
    for _, m in man.iterrows():
        path = "data/raw/" + m["file"]
        t, _ = load_series(path, m["time_unit"])
        sxx = np.sum((t - t.mean()) ** 2)
        resid_sd = per.loc[m["file"], "se"] * np.sqrt(sxx)
        out.append({"file": m["file"], "study": m["file"].split("_")[0], "t": t,
                    "resid_sd": resid_sd, "digitized": is_digitized(path)})
    return out


def ols_batch(t, Y):
    """Y: (R, n). Returns loss (= -slope) and slope SE per row."""
    n = len(t)
    tc = t - t.mean()
    sxx = np.sum(tc ** 2)
    b = (Y - Y.mean(1, keepdims=True)) @ tc / sxx
    resid = Y - Y.mean(1, keepdims=True) - b[:, None] * tc[None, :]
    s2 = np.sum(resid ** 2, 1) / (n - 2)
    return -b, np.sqrt(s2 / sxx)


def pool_batch(X, SE, method, level=0.90):
    """X, SE: (R, k). Vectorized DL (+HK / mHK / Wald); REML+HK loops over rows."""
    R, k = X.shape
    V = SE ** 2
    if method == "reml_hk":
        tau2 = np.array([tau2_reml(X[r], V[r]) for r in range(R)])
    else:
        W = 1 / V
        mfe = np.sum(W * X, 1) / np.sum(W, 1)
        Q = np.sum(W * (X - mfe[:, None]) ** 2, 1)
        C = np.sum(W, 1) - np.sum(W ** 2, 1) / np.sum(W, 1)
        tau2 = np.maximum(0, (Q - (k - 1)) / C)
    Ws = 1 / (V + tau2[:, None])
    mu = np.sum(Ws * X, 1) / np.sum(Ws, 1)
    se_w = np.sqrt(1 / np.sum(Ws, 1))
    a = 1 - (1 - level) / 2
    if method == "dl_wald":
        half = stats.norm.ppf(a) * se_w
    else:
        q = np.sum(Ws * (X - mu[:, None]) ** 2, 1) / (k - 1)
        if method == "dl_mhk":
            q = np.maximum(q, 1.0)
        half = stats.t.ppf(a, k - 1) * np.sqrt(q) * se_w
    return mu, mu - half, mu + half


def simulate(des, mu, tau, R, rng, sd_dig=0.0, sigma_floor=SIGMA_FLOOR):
    studies = sorted({d["study"] for d in des})
    theta = mu + tau * rng.standard_normal((R, len(studies)))
    idx = {s: i for i, s in enumerate(studies)}
    loss = {s: [] for s in studies}
    se = {s: [] for s in studies}
    covered = []
    for d in des:
        th = theta[:, idx[d["study"]]]
        sig = np.sqrt(max(d["resid_sd"], sigma_floor) ** 2 + (sd_dig ** 2 if d["digitized"] else 0))
        Y = 5 - th[:, None] * d["t"][None, :] + sig * rng.standard_normal((R, len(d["t"])))
        l, s = ols_batch(d["t"], Y)
        tc = stats.t.ppf(0.95, len(d["t"]) - 2)
        covered.append(np.mean(np.abs(l - th) <= tc * s))
        loss[d["study"]].append(l)
        se[d["study"]].append(s)
    X = np.empty((R, len(studies)))
    SE = np.empty((R, len(studies)))
    for s, i in idx.items():                     # inverse-variance within study
        L, S = np.array(loss[s]), np.array(se[s])
        w = 1 / S ** 2
        X[:, i] = np.sum(w * L, 0) / np.sum(w, 0)
        SE[:, i] = 1 / np.sqrt(np.sum(w, 0))
    return X, SE, float(np.mean(covered))


def performance(mu, est, low, high, R):
    sup = high < MARGIN
    rej = low > MARGIN
    inc = ~(sup | rej)
    cov = (low <= mu) & (mu <= high)
    mcse = lambda p: np.sqrt(p * (1 - p) / R)
    return {"bias": est.mean() - mu, "emp_se": est.std(ddof=1), "coverage": cov.mean(),
            "coverage_mcse": mcse(cov.mean()), "p_supported": sup.mean(), "p_inconclusive": inc.mean(),
            "p_rejected": rej.mean(), "p_mcse_max": mcse(0.5), "median_width": np.median(high - low)}


def run(R=2000, sd_dig=0.0, methods=("dl_hk", "dl_mhk", "dl_wald", "reml_hk"), seed=SEED):
    rng = np.random.default_rng(seed)
    per = pd.read_csv("results/per_series.csv")
    from src.pool import study_table, dl_pool
    st = study_table(per)
    rows = []
    for stratum in ("roots", "substrate"):
        des = designs(stratum)
        g = st[st["stratum"] == stratum]
        tau_obs = np.sqrt(dl_pool(g["loss"].to_numpy(), g["se"].to_numpy())[3])
        for tau in sorted({0.0, 0.25, round(tau_obs, 3)}):
            for mu in MUS:
                X, SE, series_cov = simulate(des, mu, tau, R, rng, sd_dig)
                for m in methods:
                    est, lo, hi = pool_batch(X, SE, m)
                    rows.append({"stratum": stratum, "k": X.shape[1], "tau": tau,
                                 "tau_is_observed": tau == round(tau_obs, 3), "true_mu": mu,
                                 "method": m, "sd_dig": sd_dig, "R": R,
                                 "series_ci_coverage": series_cov, **performance(mu, est, lo, hi, R)})
    return pd.DataFrame(rows)


def plot(res, path):
    prim = res[(res["method"] == "dl_hk") & res["tau_is_observed"]]
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.4), sharey=True)
    for ax, (stratum, g) in zip(axes, prim.groupby("stratum")):
        g = g.sort_values("true_mu")
        x = np.arange(len(g))
        ax.bar(x, g["p_supported"], color="tab:green", label="supported")
        ax.bar(x, g["p_inconclusive"], bottom=g["p_supported"], color="0.75", label="inconclusive")
        ax.bar(x, g["p_rejected"], bottom=g["p_supported"] + g["p_inconclusive"], color="tab:red",
               label="rejected")
        ax.set_xticks(x)
        ax.set_xticklabels([f"{m:g}" for m in g["true_mu"]])
        ax.set_xlabel("true loss, log10/week")
        ax.set_title(f"{stratum}: k = {g['k'].iloc[0]}, tau = {g['tau'].iloc[0]:.2f}", fontsize=9)
    axes[0].set_ylabel("probability of verdict")
    axes[1].legend(fontsize=8, loc="upper left", bbox_to_anchor=(1, 1))
    fig.suptitle("Simulated verdicts of the primary pipeline (DL + HK, margin 0.1)", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=2000)
    ap.add_argument("--sd-dig", type=float, default=0.0, help="extra SD on digitized points (log10)")
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    os.makedirs(FIG, exist_ok=True)
    res = run(a.reps, a.sd_dig)
    tag = "" if a.sd_dig == 0 else f"_dig{a.sd_dig:g}"
    res.to_csv(f"{OUT}/simulation{tag}.csv", index=False)
    plot(res, f"{FIG}/simulation_verdicts{tag}.png")
    cols = ["stratum", "tau", "true_mu", "method", "bias", "coverage", "p_supported", "p_inconclusive",
            "p_rejected", "series_ci_coverage"]
    print(res[cols].round(3).to_string(index=False))
