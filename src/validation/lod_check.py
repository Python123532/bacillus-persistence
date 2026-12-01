"""Detection-limit check: find stated detection limits in series headers and flag points at or below them."""
import re
import glob
import pandas as pd

PAT = re.compile(r"(detection limit|limit of detection|LOD)[^0-9]*([0-9.]+)\s*log", re.I)


def run():
    rows = []
    for path in sorted(glob.glob("data/raw/*.csv")):
        header = "".join(l for l in open(path) if l.startswith("#"))
        m = PAT.search(header)
        df = pd.read_csv(path, comment="#")
        row = {"file": path.split("/")[-1], "lod_log10": float(m.group(2)) if m else None,
               "min_log10": df["log10_value"].min()}
        row["n_at_or_below_lod"] = int((df["log10_value"] <= row["lod_log10"]).sum()) if m else None
        rows.append(row)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    r = run()
    r.to_csv("results/validation/lod_check.csv", index=False)
    print(r[r["lod_log10"].notna()].to_string(index=False))
    print(f"\n{r['lod_log10'].notna().sum()} of {len(r)} series state a detection limit; "
          f"points at or below it: {int(r['n_at_or_below_lod'].fillna(0).sum())}")
