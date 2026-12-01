"""Monte Carlo propagation of digitizing error (post-hoc sensitivity).
Adds N(0, sd^2) to every point of every digitized series (header mentions WebPlotDigitizer),
re-runs the primary pipeline (per-series slope -> within-study IV -> DL + HK -> verdict), repeats.
--sd is required on purpose: use the SD of re-digitizing differences from the intra-/inter-rater check,
divided by sqrt(2) (a difference of two readings has twice the variance of one reading).
Run only after the amendment for this check is dated."""
import os
import argparse
import numpy as np
import pandas as pd
from scipy import stats
from src.equivalence import loss_rate, verdict
from src.run_series import load_series
from src.pool import study_table, dl_pool
from src.validation.simulation import is_digitized

SEED = 20261130


def load_all():
    man = pd.read_csv("data/series_manifest.csv", comment="#")
    rows = []
    for _, m in man.iterrows():
        path = "data/raw/" + m["file"]
        t, y = load_series(path, m["time_unit"])
        rows.append({"file": m["file"], "stratum": m["stratum"], "role": m["role"],
                     "study": m["file"].split("_")[0], "t": t, "y": y, "digitized": is_digitized(path)})
    return rows


def pooled_once(series, rng, sd):
    per = []
    for s in series:
        y = s["y"] + (rng.normal(0, sd, len(s["y"])) if (s["digitized"] and sd > 0) else 0)
        loss, low, high = loss_rate(s["t"], y, 0.90)
        se = (high - loss) / stats.t.ppf(0.95, len(s["t"]) - 2)
        per.append({"file": s["file"], "stratum": s["stratum"], "role": s["role"],
                    "study": s["study"], "loss": loss, "se": se})
    st = study_table(pd.DataFrame(per))
    out = {}
    for stratum, g in st.groupby("stratum"):
        if len(g) >= 2:
            mu, lo, hi, _ = dl_pool(g["loss"].to_numpy(), g["se"].to_numpy())
            out[stratum] = (mu, lo, hi, verdict(lo, hi))
    return out


def run(sd, reps=1000, seed=SEED):
    rng = np.random.default_rng(seed)
    series = load_all()
    rows = []
    for r in range(reps):
        for stratum, (mu, lo, hi, v) in pooled_once(series, rng, sd).items():
            rows.append({"rep": r, "stratum": stratum, "loss": mu, "low": lo, "high": hi, "verdict": v})
    draws = pd.DataFrame(rows)
    summ = []
    for stratum, g in draws.groupby("stratum"):
        row = {"stratum": stratum, "sd": sd, "reps": reps,
               "n_digitized_primary": sum(s["digitized"] for s in series
                                          if s["stratum"] == stratum and s["role"] == "primary")}
        for v in ("supported", "inconclusive", "rejected"):
            row[f"p_{v}"] = (g["verdict"] == v).mean()
        for c in ("loss", "low", "high"):
            row[f"{c}_q05"], row[f"{c}_q50"], row[f"{c}_q95"] = g[c].quantile([0.05, 0.5, 0.95])
        summ.append(row)
    return draws, pd.DataFrame(summ)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--sd", type=float, required=True, help="digitizing SD per point, log10")
    ap.add_argument("--reps", type=int, default=1000)
    a = ap.parse_args()
    os.makedirs("results/validation", exist_ok=True)
    draws, summ = run(a.sd, a.reps)
    summ.to_csv(f"results/validation/digitize_mc_sd{a.sd:g}.csv", index=False)
    print(summ.round(3).T.to_string())
