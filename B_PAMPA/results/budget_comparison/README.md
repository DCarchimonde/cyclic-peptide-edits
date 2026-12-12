# B_18 and B_19 · Frozen comparisons

These summary tables came from one CPU run of the scripts at [9922d7d](https://github.com/DCarchimonde/cyclic-peptide-edits/commit/9922d7d094e8e81867e4e99671c28d3701f6e3bf). Reproduce from the B_PAMPA directory with `python -X utf8 run_b.py budget-batch --threads 2`. The optional Ly margin table uses the existing B_17 run. All other tables use the frozen public benchmark. No new measurements were collected.

The outcome is first-choice regret in the recorded log10 PAMPA units, averaged equally across parents. It is the measured best available outcome minus the outcome for the predicted choice, averaging ties. Smaller values are better. The menus contain only the eligible, measured variants. All comparisons here are retrospective. There are two studies, with 636 and 458 parents, not 1,094 independent studies. The 20 design repetitions share observations.

## B_18 · Study swap

The primary comparison uses a zero prior and query_trace with 16 two-site support panels per held-out sublibrary. This costs 32 variant measurements. Local and external donor pools have equal size, with query backbones excluded. Replacing the donor study also changes structural coverage.

| Target | Same-study regret | Other-study regret | Sublibraries favoring same study | Structural variance fraction, same / other |
|---|---:|---:|---:|---:|
| Townsend | 0.1300 | 0.1914 | 28/36 | 0.663 / 0.132 |
| Kelly | 0.1661 | 0.2145 | 15/19 | 0.633 / 0.132 |

See source_swap.csv for the full grid. The structural variance fraction is a kernel design statistic. It does not measure variance explained in observed outcomes. prior_ablation.csv uses the full within-study pool. b16_replay.csv records the 16 reference checks. In ly_margins.csv, query_trace still misses the best site on 18a and 19a and makes both mean margins more negative. This small transfer case provides no generalization guarantee.

## B_19 · Shared budget

In the primary scenario each study has five blocks of whole sublibraries. Each block receives a cap of 16 individual variant measurements. The direct methods spend that budget on target menus and can use those measured answers. The calibration methods buy other panels and leave target outcomes unobserved. Compare these policies on total utility and distinguish their information sets.

| Target | Adaptive KG | Query trace | Query nearest | Frozen | Direct margin | Contrast D-optimal |
|---|---:|---:|---:|---:|---:|---:|
| Townsend | 0.1578 | 0.1565 | 0.1549 | 0.1487 | 0.1372 | 0.1336 |
| Kelly | 0.2178 | 0.2009 | 0.1855 | 0.2374 | 0.2188 | 0.2264 |

The adaptive method has higher regret in all four primary contrasts. The proposed half-budget advantage over query_trace at 32 measurements also fails in both studies. Switching to whichever comparator happened to work best in each study would require a new evaluation.

- primary.csv and practical.csv give the prespecified and operational comparisons. budget_curve.csv lists every method and cap. rescue_harm.csv counts changes relative to the frozen rule.
- budget_replay.csv checks 16 archived comparisons. plan.json records the runner, scripts, input fingerprints, libraries and design settings.
- B_20 and B_21 are follow-up analyses developed after observing these tables. Neither constitutes independent external validation.

