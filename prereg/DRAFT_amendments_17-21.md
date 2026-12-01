# DRAFT amendments 17-21 (not yet part of the pre-registration)

Rewrite these in your own words, put in the real date, and append them to the pre-registration only when you adopt them. Delete this file afterwards. Leave every `Timing` line in. Amendments 19 and 20 count as pre-specified only if you date them **before** you run `--post-amendment`.

### Amendment 17 (DATE): Post-hoc sensitivity panel
- **Problem:** The validation review (2026-11-30) found three issues. The roots verdict depends on the pooling method. The 0.1 margin has no written justification. AICc model selection at n <= 5 is driven by the penalty term.
- **Changes:** None to the primary analysis. Add `src/validation/sensitivity.py`. It reports a method panel (REML + HK, modified HK, Wald-z, and Bayesian half-normal tau at scales 0.25 / 0.5 / 1.0), 90% prediction intervals, an equivalence curve over margins 0.02-0.50, a margin table, an SE floor (sigma = 0.1 / 0.2 / 0.3 log), an AICc penalty table and Akaike weights. Model selection is relabeled as descriptive only.
- **Timing:** Post-hoc. The method-panel and SE-floor values were seen in the review before this amendment was written.

### Amendment 18 (DATE): Simulation study of the H1 pipeline
- **Changes:** Add `src/validation/simulation.py` (ADEMP). It keeps each primary series' time points, sets true loss to 0 / 0.05 / 0.1 / 0.3 / 1.0, sets tau to 0, 0.25 and the observed DL tau, and uses the residual SD floored at 0.1 log. It runs 2,000 repetitions per setting with seed 20261130, and reports bias, coverage, verdict probabilities and Monte Carlo SEs.
- **Timing:** Post-hoc. It uses no outcome values, only the designs and residual SDs. It cannot change any verdict.

### Amendment 19 (DATE): Out-of-sample checks
- **Rule (fixed before running):** see the docstring in `src/validation/holdout.py`. The held-out series are the non-primary series whose study is not in that stratum's primary pool: Ten x2, Jin and Jia x3. A series counts as "inside" if its loss is within its stratum's 90% DL prediction interval. Strata with fewer than 3 studies are "not testable". The script also runs leave-one-study-out, and computes Ross 1996 Bf and Af anchored at each series' first point.
- **Timing:** Dated before `python -m src.validation.holdout` was run on the real data.

### Amendment 20 (DATE): Digitizing error
- **Changes:** Re-digitize about 8-10 series, drawn at random (log the draw), at least 7 days later and blind to the old CSVs. Report the ICC and the mean absolute difference in log10. Then set sd = SD(differences)/sqrt(2) and run `python -m src.validation.digitize_mc --sd <sd>` with 1,000 repetitions and seed 20261130. Report the verdict frequencies.
- **Timing:** Dated before the re-digitizing and before the Monte Carlo run.

### Amendment 21 (DATE): Detection limits
- **Result:** Only one of 38 series states a detection limit (Li 2023, 1 log CFU/mL). Its lowest value is 4.13, so no point is censored and no censored regression is needed.
