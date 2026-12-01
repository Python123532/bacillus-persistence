# Post-hoc validation results (2026-11-30)

All results below are sensitivity checks. The primary Amendment 11 results did not change: re-running the pipeline reproduced every `results/*.csv` to within $10^{-8}$. The one exception is the known logistic-loss AICc optimizer noise (±3.8), which changed no label.

## 1. Method panel (`method_panel.csv`)

| Stratum | DL+HK (primary) | REML+HK | DL+mHK | DL+Wald | Bayes 0.25 / 0.5 / 1.0 |
|---|---|---|---|---|---|
| roots | [-0.006, 1.600] inc. | [-0.006, 1.601] inc. | [-0.075, 1.670] inc. | [0.187, 1.407] **rej.** | rej. / rej. / inc. |
| substrate | [-0.147, 0.197] inc. | [-0.181, 0.359] inc. | [-0.147, 0.197] inc. | [-0.055, 0.105] inc. | inc. / inc. / inc. |

90% prediction intervals: roots [-1.62, 3.21], substrate [-0.22, 0.27].

## 2. Simulation study (`simulation.csv`, `figures/validation/simulation_verdicts.png`)

The simulation used 2,000 repetitions per setting with seed 20261130.

- **Known-answer check passed.** Per-series 90% intervals covered the true loss 0.897-0.905 of the time in every setting.
- **Roots, at the observed $\tau = 0.74$:**
  - If the true loss is 0, the pipeline returns "supported" only 8% of the time.
  - If the true loss is 1.0 log/wk (90% loss per week), it returns "rejected" only 59% of the time.
  - So an inconclusive result is what this design produces most of the time, whatever the truth is.
- **Substrate, at the observed $\tau = 0.07$:** if the true loss is 0, the pipeline returns "supported" 53% of the time.
- **HK coverage of the 90% interval is good when heterogeneity is real** (roots at $\tau = 0.74$: 0.89-0.91).
- **HK undercovers when $\tau$ is small.** Coverage is about 0.84 at $\tau = 0$ and 0.78-0.82 for substrate.
  - **Cause:** within-study weights use residual SEs from series with 1-4 df, and those SEs are noisy.
  - Replacing them with the true SEs restores coverage to 0.90 (substrate 0.898, roots 0.905).
- **Wald-z coverage is 0.66-0.79 in every setting.** This is why the roots "rejected" under Wald-z should not be trusted.

## 3. SE floor (`se_floor.csv`)

- No verdict changes at $\sigma$ = 0.1, 0.2 or 0.3 log.
- Roots bounds move by at most 0.01.
- The substrate upper bound rises from 0.197 to 0.267 at $\sigma$ = 0.3. That is more movement than the review's "<0.02" claim, which was about roots only.

## 4. Margin (`margin_table.csv`, `equivalence_curve.csv`)

- A margin of 0.1 log/wk means 20.6% loss per week, 84.2% over 8 weeks and 93.7% over 12 weeks.
- Replacing that loss takes $5.07\times10^{8}$ CFU/wk (22,000 CFU/mL in 100 L).
- The smallest margin each stratum could support is 0.20 for substrate, 0.56 for solution and 1.60 for roots.

## 5. AICc (`aicc_penalty.csv`, `akaike_weights.csv`)

- The log-linear model pays an extra penalty over the constant model: 12.0 at n = 4, 6.67 at n = 5, 5.0 at n = 6 and 4.2 at n = 7.
- To be favored at n = 4 it needs about a 55× reduction in RSS.
- Akaike weights are blank for n = 3 series, because only one model can be fitted there.

## 6. Detection limits (`lod_check.csv`)

- One series states a detection limit: Li, 1 log CFU/mL. Its lowest value is 4.13.
- No censored points.

## 7. Not run yet, on purpose

- **Hold-out, LOSO and Bf/Af:** the rule is in the `holdout.py` docstring. Date Amendment 19 first, then run it.
- **Digitizing Monte Carlo:** it needs the SD from your re-digitizing check (Amendment 20).
- 21 of the 38 series are digitized.
