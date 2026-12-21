# Item 14 · What do the directional prices add?

This is a post hoc matched ablation of R13 on the same 29 panels. Forecasts,
eligibility, prices, simulation seeds, read costs, default choices and the
two-reads-per-group total stay fixed. All policies maximize an additive forecast
objective over a skip, the top pair or a longer ranked prefix. A skip retains
the predicted leader. The comparison policy "two" measures each top pair.

## Run

Keep E17 and R13 next to each other. Use the R13 Python environment. From their
parent directory run

    python -B E17/m14/ablation.py

The offline run uses prefix_losses.csv. With all original data tables restored
in R13, append --raw to reconstruct those losses. No files in R13 are modified.
The external document resampling uses the same draws and exact-spend tie rule
as R13/checks/reopt.py. The vectorized recurrence is checked against the
original scalar solver. Full-roster lists, forecast minima and archived scores
are checked against R13 whenever the corresponding policy was archived.

## Comparisons

| Optimization prices | Unguarded | With the matching weighted guard |
|---|---|---|
| Unit prices | prefix | guard |
| Both point multipliers | cal | cal_guard |
| Both stressed multipliers | stress | new |
| Stressed skip price only | cost_raw | cost_only |
| Stressed expansion price only | gain_raw | gain_only |

The key incremental comparisons are cal versus prefix, stress versus cal,
and new versus guard. The first two isolate point pricing and the additional
one-standard-error stress before the guard. The third tests the combined
change with the same guard procedure on both sides. A single-arm variant
prices only that arm in both the optimization and the guard. The other arm
keeps unit prices. Each guard returns Top two if its own forecast minimum
does not exceed 1e-9. Realized metrics never use those prices.

For A versus B, delta_regret is average regret A minus B in the endpoint's
score units. Lower is better. Delta_hit is the difference in hit fractions
A minus B. Higher is better. Least_gain minimizes the average of f(r_B)
minus f(r_A) over one common penalty with jump in [0,1] and slopes in [1,3].
Regrets r are divided by the archived calibration scale. Higher is better.
This is a direct comparison. Subtracting two separately minimized scores
versus Top two would answer a different question.

## Uncertainty and numerical checks

ExternalPapp resamples 39 entire source documents 10,000 times with seed
92817. The roster is rebuilt with multiplicities. Every list is reoptimized
at exactly 2G reads for the resampled G. Repeated copies may receive different
actions and retain the original group's 8,192 draws. Models and prices stay
fixed. A lower bound on each weighted guard uses 0.002-wide bins, the
exact hit jump, and the plan CDF at the left edge minus the left limit of
the baseline CDF at the right edge. The integral uses the minimum of this
difference and three times this difference. If the resulting lower bound
cannot certify acceptance, the exact finite-distribution integral decides.
The full roster also uses the exact calculation, independently checked by
weighted quantile coupling. Every observed least gain is recomputed from
the empirical score distribution in its own resample.

The lower-bound grid covers the largest regret among **all** actions,
including skipped groups. A grid ending at the largest Top two regret alone
can miss an adverse tail. With the complete support, the 10,001 new-policy
schedules reproduce the archived count-matrix SHA-256 digest, and the minimum
bootstrap lower bound is 0.01935120676. The code also checks every new-versus-two
resampled outcome against R13/checks/reopt_draws.csv.

Ki summaries give each of the 19 eligible targets equal weight. The adverse
penalty is optimized separately per target before averaging. Whole targets
are resampled 10,000 times with the same seed, retaining the complete budgeted
task within each target. Targets may share molecules. The nine historical
panels are descriptive, including the repeat fit on Papp. Percentile intervals
are pointwise 2.5th and 97.5th percentiles. The paired comparisons reuse
outcomes and are exploratory. They do not independently confirm calibration.

## Files

- policies.csv and guard_checks.csv give full-roster scores and acceptance checks.
- contrasts.csv lists all 12 direct comparisons per panel. Movement counts
  distinct read slots reassigned. Gross quantities sum the unscaled within-panel
  differences. Smaller and larger count groups with lower and higher regret in A.
- changes.csv lists every changed prefix by original one-based group index.
- prefix_losses.csv stores the observed regret at every allowed prefix length.
- intervals.csv gives the document and equal-target percentile summaries.
- ki_counts.csv counts per-target directions (numerical tie tolerance 1e-11).
- run.log records the full run using the original tables.
- fixed_vs_replanned.csv is built with python -B E17/m14/fixed.py after the
  main script. It compares fixed-list and reallocated intervals using the
  same paired document draws. The off_budget columns count draws where
  reweighting the full-data list would no longer spend exactly 2G reads.
  Those lists measure conditional sampling sensitivity only.

## Reading the results

The new rule beat Top two on ExternalPapp in the reallocation analysis.
Its direct least gain over the uncalibrated guarded prefix policy was
0.04261 with a paired interval of −0.05468 to 0.10099. The two policies
moved 10 reads across 15 groups. Three groups improved, one deteriorated
and 11 retained the same regret. Point calibration and the extra stress
had positive individual estimates but both intervals spanned zero. The
skip-only pricing variant changed two group choices relative to the full
rule while returning identical regrets. None of these results isolates
the two-direction calibration as the source of the gain over Top two.

On Ki, the full rule had lower hit rates than the unit-price guard in 15
of 19 targets. Their average direct least gain was −0.07477 with interval
−0.10970 to −0.04277. A negative minimum identifies an adverse penalty.
It does not establish that the other policy wins at every penalty.
