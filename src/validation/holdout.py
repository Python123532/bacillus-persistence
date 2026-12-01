"""Out-of-sample checks (post-hoc). Rule fixed here before any real-data run:

HOLD-OUT RULE
  Held-out series = every non-primary series whose study is NOT in that stratum's primary pool
  (currently Ten 2026 x2 [solution], Jin 2026 [roots], Jia 2015 x3 [roots]).
  A held-out series "falls inside" if its OLS loss (log10/week) lies inside the 90% DL prediction
  interval of its stratum's primary pool (IntHout 2016: mu +/- t(k-2) sqrt(tau2 + SE^2)).
  Strata with fewer than 3 primary studies have no prediction interval: reported "not testable".
  Expected rate if the pooled model is right: about 90%. Jia's 3 series are one study; count it once too.
LEAVE-ONE-STUDY-OUT
  For each primary study in a stratum with k >= 4 studies, pool the other k-1 (DL), compute their 90% PI,
  record whether the left-out study's estimate falls inside.
BIAS / ACCURACY FACTORS (Ross 1996)
  For each held-out series, anchor at its first observed point and predict later points with the pooled
  loss: yhat_t = y_0 - mu * (t - t_0). Bf = 10^mean(yhat - y), Af = 10^mean|yhat - y| (log10 counts).
  Bf > 1: model predicts more survivors than observed = fail-dangerous for a cartridge (under-dosing).
Run only after the amendment for these checks is dated (python -m src.validation.holdout)."""
import os
import numpy as np
import pandas as pd
from src.pool import study_table
from src.validation.meta import pool
from src.run_series import load_series


def stratum_pi(studies, stratum):
    g = studies[studies["stratum"] == stratum]
    if len(g) < 3:
        return None
    r = pool(g["loss"].to_numpy(), g["se"].to_numpy(), "dl", "hk")
    return r["mu"], r["pi_low"], r["pi_high"]


def heldout_rows(per):
    prim = per[per["role"] == "primary"]
    pooled_studies = {(s, st) for s, st in zip(prim["stratum"], prim["study"])}
    return per[(per["role"] != "primary") &
               [(s, st) not in pooled_studies for s, st in zip(per["stratum"], per["study"])]]


def bias_accuracy(t, y, mu):
    d = (y[0] - mu * (t - t[0]))[1:] - y[1:]
    return 10 ** d.mean(), 10 ** np.abs(d).mean()


def holdout(per, manifest):
    studies = study_table(per)
    unit = manifest.set_index("file")["time_unit"]
    rows = []
    for _, r in heldout_rows(per).iterrows():
        pi = stratum_pi(studies, r["stratum"])
        row = {"file": r["file"], "stratum": r["stratum"], "study": r["study"], "loss": r["loss"]}
        if pi is None:
            row["note"] = "not testable (<3 primary studies)"
        else:
            mu, lo, hi = pi
            t, y = load_series("data/raw/" + r["file"], unit[r["file"]])
            bf, af = bias_accuracy(t, y, mu)
            row.update({"pooled_mu": mu, "pi_low": lo, "pi_high": hi,
                        "inside_pi": bool(lo <= r["loss"] <= hi), "Bf": bf, "Af": af})
        rows.append(row)
    return pd.DataFrame(rows)


def loso(per):
    studies = study_table(per)
    rows = []
    for stratum, g in studies.groupby("stratum"):
        if len(g) < 4:
            continue
        for i, r in g.iterrows():
            rest = g.drop(i)
            p = pool(rest["loss"].to_numpy(), rest["se"].to_numpy(), "dl", "hk")
            rows.append({"stratum": stratum, "left_out": r["study"], "loss": r["loss"],
                         "pi_low": p["pi_low"], "pi_high": p["pi_high"],
                         "inside_pi": bool(p["pi_low"] <= r["loss"] <= p["pi_high"])})
    return pd.DataFrame(rows)


if __name__ == "__main__":
    per = pd.read_csv("results/per_series.csv")
    man = pd.read_csv("data/series_manifest.csv", comment="#")
    os.makedirs("results/validation", exist_ok=True)
    h, l = holdout(per, man), loso(per)
    h.to_csv("results/validation/holdout.csv", index=False)
    l.to_csv("results/validation/loso.csv", index=False)
    print("HOLD-OUT\n", h.round(3).to_string(index=False))
    print("\nLEAVE-ONE-STUDY-OUT\n", l.round(3).to_string(index=False))
