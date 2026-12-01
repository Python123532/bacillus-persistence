"""Single entry point. Usage (from repo root):
  python run_all.py                 primary pipeline (steps 1-9 of the README) + tests
  python run_all.py --validation    also the post-hoc validation checks that need no new outcome data
  python run_all.py --post-amendment --dig-sd X
                                    also hold-out / LOSO / Bf-Af and digitizing Monte Carlo.
                                    Run only after the amendments for them are dated in prereg/.
"""
import argparse
import subprocess
import sys

PRIMARY = ["src.run_series", "src.run_piecewise", "src.check_pasura", "src.pool", "src.fit_oliveira",
           "src.plot_oliveira", "src.forest_plot", "src.results_table", "src.evidence_map",
           "src.check_logistic", "src.persistence_models", "src.quality"]
VALIDATION = [["src.validation.sensitivity"], ["src.validation.lod_check"], ["src.validation.simulation"]]


def step(args):
    print(f"\n=== python -m {' '.join(args)}", flush=True)
    subprocess.run([sys.executable, "-m", *args], check=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--validation", action="store_true")
    ap.add_argument("--post-amendment", action="store_true")
    ap.add_argument("--dig-sd", type=float)
    a = ap.parse_args()
    for m in PRIMARY:
        step([m])
    if a.validation or a.post_amendment:
        for s in VALIDATION:
            step(s)
    if a.post_amendment:
        if a.dig_sd is None:
            sys.exit("--post-amendment needs --dig-sd (from the re-digitizing check)")
        step(["src.validation.holdout"])
        step(["src.validation.digitize_mc", "--sd", str(a.dig_sd)])
    step(["pytest", "-q"])
