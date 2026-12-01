"""Post-hoc sensitivity checks (validation review 2026-11-30). Primary analysis unchanged.
Outputs in results/validation/:
  method_panel.csv      pooled interval under DL+HK (primary), REML+HK, DL+mHK, DL+Wald, Bayes half-normal
  equivalence_curve.csv verdict for every margin 0.02-0.50 (primary interval)
  margin_table.csv      what each margin means: % loss/week, 8/12-week loss, cartridge dose (simulator formula)
  aicc_penalty.csv      extra AICc penalty of log-linear vs constant by n, and the RSS ratio needed
  akaike_weights.csv    Akaike weights from results/persistence_models.csv
  se_floor.csv          primary pooling with SE >= sigma/sqrt(Sxx), sigma = 0.1/0.2/0.3 log
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from src.equivalence import verdict
from src.pool import study_table, dl_pool
from src.run_series import load_series
from src.validation.meta import pool, bayes_halfnormal

OUT = "results/validation"
FIG = "figures/validation"
MARGIN = 0.1


def primary_studies():
    return study_table(pd.read_csv("results/per_series.csv"))


def method_panel(studies):
    rows = []
    for stratum, g in studies.groupby("stratum"):
        x, se = g["loss"].to_numpy(), g["se"].to_numpy()
        if len(x) < 2:
            continue
        specs = [("DL + HK (primary)", "dl", "hk"), ("REML + HK", "reml", "hk"),
                 ("DL + modified HK", "dl", "mhk"), ("DL + Wald-z", "dl", "wald")]
        for label, tm, ci in specs:
            r = pool(x, se, tm, ci)
            rows.append({"stratum": stratum, "k": len(x), "method": label, "loss": r["mu"],
                         "low": r["low"], "high": r["high"], "tau2": r["tau2"],
                         "pi_low": r["pi_low"], "pi_high": r["pi_high"],
                         "verdict": verdict(r["low"], r["high"], MARGIN)})
        for s in (0.25, 0.5, 1.0):
            r = bayes_halfnormal(x, se, s)
            rows.append({"stratum": stratum, "k": len(x), "method": f"Bayes half-normal tau, scale {s}",
                         "loss": r["mu"], "low": r["low"], "high": r["high"],
                         "verdict": verdict(r["low"], r["high"], MARGIN)})
    return pd.DataFrame(rows)


def primary_intervals(studies):
    """Primary interval per stratum; unpooled single-study strata use the study interval (t, n-2 df)."""
    per = pd.read_csv("results/per_series.csv")
    out = {}
    for stratum, g in studies.groupby("stratum"):
        if len(g) >= 2:
            mu, lo, hi, _ = dl_pool(g["loss"].to_numpy(), g["se"].to_numpy())
            out[stratum] = (mu, lo, hi, "pooled")
        else:
            r = per[(per["stratum"] == stratum) & (per["role"] == "primary")].iloc[0]
            out[stratum] = (r["loss"], r["low"], r["high"], "unpooled")
    return out


def equivalence_curve(studies, margins=None):
    margins = np.round(np.arange(0.02, 0.5001, 0.01), 2) if margins is None else margins
    rows = []
    for stratum, (mu, lo, hi, kind) in primary_intervals(studies).items():
        for m in margins:
            rows.append({"stratum": stratum, "kind": kind, "margin": m, "low": lo, "high": hi,
                         "verdict": verdict(lo, hi, m)})
    return pd.DataFrame(rows)


def plot_equivalence(studies, path):
    iv = primary_intervals(studies)
    names = sorted(iv)
    fig, ax = plt.subplots(figsize=(8, 3.2))
    for i, stratum in enumerate(names):
        mu, lo, hi, kind = iv[stratum]
        ax.plot([lo, hi], [i, i], color="0.2", lw=2)
        ax.plot(mu, i, "o", color="0.2")
        ax.text(hi + 0.04, i, f"supported only if margin > {hi:.2f}", va="center", fontsize=8)
    ax.axvline(MARGIN, color="tab:red", ls="--", lw=1)
    ax.text(MARGIN + 0.02, -0.45, "pre-registered margin 0.1", color="tab:red", fontsize=8)
    ax.axvline(0, color="0.6", lw=0.8)
    ax.set_yticks(range(len(names)))
    ax.set_yticklabels([f"{s} ({iv[s][3]})" for s in names])
    ax.set_ylim(-0.7, len(names) - 0.4)
    ax.set_xlim(min(v[1] for v in iv.values()) - 0.1, max(v[2] for v in iv.values()) + 1.0)
    ax.set_xlabel("loss rate, log10 per week (90% CI)")
    ax.set_title("Smallest equivalence margin each stratum could support", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def margin_table(margins=(0.02, 0.05, 0.1, 0.2, 0.3, 0.5), c_target=22000, v_res_l=100):
    rows = []
    for m in margins:
        kept = 10 ** (-m)
        rows.append({"margin_log10_per_wk": m, "loss_pct_per_wk": 100 * (1 - kept),
                     "loss_pct_8wk": 100 * (1 - kept ** 8), "loss_pct_12wk": 100 * (1 - kept ** 12),
                     "replenish_cfu_per_wk": m * np.log(10) * c_target * v_res_l * 1000})
    return pd.DataFrame(rows)


def aicc_penalty_table(ns=range(4, 13), threshold=4):
    """AICc with k excluding variance (as in persistence_models.py): line k=2, constant k=1."""
    rows = []
    for n in ns:
        pen = lambda k: 2 * k + 2 * k * (k + 1) / (n - k - 1)
        extra = pen(2) - pen(1)
        rows.append({"n": n, "extra_penalty_line_vs_constant": extra,
                     "rss_ratio_needed_for_line_dAICc_gt_4": np.exp((extra + threshold) / n)})
    return pd.DataFrame(rows)


def akaike_weights(pm):
    cols = [c for c in pm.columns if c.startswith("aicc_")]
    rows = []
    for _, r in pm.iterrows():
        a = r[cols].astype(float)
        a = a[a.notna()]
        row = {"file": r["file"], "stratum": r["stratum"], "role": r["role"], "n": r["n"]}
        row["n_models"] = len(a)
        if len(a) >= 2:                                    # one model = weight 1 by construction, uninformative
            w = np.exp(-0.5 * (a - a.min()))
            w /= w.sum()
            for c, val in w.items():
                row["w_" + c[5:]] = val
        rows.append(row)
    return pd.DataFrame(rows)


def series_sxx():
    man = pd.read_csv("data/series_manifest.csv", comment="#")
    out = {}
    for _, m in man.iterrows():
        t, _ = load_series("data/raw/" + m["file"], m["time_unit"])
        out[m["file"]] = np.sum((t - t.mean()) ** 2)
    return out


def se_floor(sigmas=(0.1, 0.2, 0.3)):
    per = pd.read_csv("results/per_series.csv")
    sxx = series_sxx()
    rows = []
    for s in (0.0,) + tuple(sigmas):
        p = per.copy()
        floor = s / np.sqrt(p["file"].map(sxx))
        p["se"] = np.maximum(p["se"], floor)
        st = study_table(p)
        for stratum, g in st.groupby("stratum"):
            if len(g) < 2:
                continue
            mu, lo, hi, tau2 = dl_pool(g["loss"].to_numpy(), g["se"].to_numpy())
            rows.append({"sigma_floor": s, "stratum": stratum, "n_series_floored":
                         int((floor[p["role"].eq("primary") & p["stratum"].eq(stratum)] >
                              per["se"][p["role"].eq("primary") & p["stratum"].eq(stratum)]).sum()),
                         "loss": mu, "low": lo, "high": hi, "tau2": tau2,
                         "verdict": verdict(lo, hi, MARGIN)})
    return pd.DataFrame(rows)


def main():
    os.makedirs(OUT, exist_ok=True)
    os.makedirs(FIG, exist_ok=True)
    st = primary_studies()
    outputs = {
        "method_panel": method_panel(st),
        "equivalence_curve": equivalence_curve(st),
        "margin_table": margin_table(),
        "aicc_penalty": aicc_penalty_table(),
        "akaike_weights": akaike_weights(pd.read_csv("results/persistence_models.csv")),
        "se_floor": se_floor(),
    }
    for name, df in outputs.items():
        df.to_csv(f"{OUT}/{name}.csv", index=False)
    plot_equivalence(st, f"{FIG}/equivalence_curve.png")
    pd.set_option("display.width", 200)
    for name in ("method_panel", "margin_table", "aicc_penalty", "se_floor"):
        print(f"\n{name.upper()}\n", outputs[name].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
