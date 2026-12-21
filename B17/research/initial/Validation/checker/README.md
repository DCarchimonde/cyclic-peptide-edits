# Independent reconstruction of observed scores

Run in the extracted study folder.

    python -B checker/check.py
    python -B checker/check.py --evaluate

The first command runs synthetic checks only. The second requires NumPy, threadpoolctl, the frozen JSON schedules in frozen/ and extra/ and the original public CSVs in raw/. Use --raw, --frozen, --extra and --out to change directories. The evaluator checks input digests and never downloads files. It consumes the frozen group membership, forecast order, scale, schedule components and probabilities. It does not train a predictor or invoke the design code.

## Checks

The scoring path uses 50-digit decimal arithmetic and the logarithmic identity for asinh. A skip retains the first ranked candidate, with no measurements charged. Every positive purchase includes the leader and at least one other compound. Each noninitial component must consume exactly twice the number of groups. The full observed catalogue determines the maximum for scoring only. Exact hits include ties. The output files omit individual candidate names.

For policy A against policy B define C as the difference of the empirical CDFs of calibrated regret. A positive C at zero is a higher hit rate. The worst expected advantage is the area above zero minus three times the area below zero, plus the smaller of the hit-rate difference and zero. The unit of this gain is dimensionless. The shared adversary sees the mixture probabilities before the schedule is drawn. A different objective would result from computing a separate worst penalty per schedule.

Two independent calculations check the adverse value. The point estimator sorts each policy's probability masses at their observed regrets and couples them by equal cumulative probability, dividing each overlap length between the positive and negative contributions according to the order of the two regrets. For every threshold the two qualifying sets are nested prefixes under this coupling, so their difference has only one sign. Integration recovers the positive and negative areas separately. The resampling estimator instead sums signed CDF jumps and integrates over all consecutive thresholds. Their full-sample values must agree.

## Output

- audit.csv has one record per fit and policy. Regret uses each endpoint's transformed score, coverage means regret at most half of sigma, and hit rate counts a reported maximum including ties. Both areas, the adverse advantage and the hit difference compare the named policy to Top two. A mixed policy can have a fractional expected hit count.
- intervals.csv compares mean versus whole, robust versus two and the four pre-scoring sensitivity policies versus two. Differences in regret, hit rates and coverage use A minus B. Advantage uses loss of B minus loss of A. Each percentile range uses 10,000 paired group resamples with seed 92817 and fixed lists. Each draw recomputes its own worst shared penalty. The leave-one-group-out ranges omit only evaluation records, with no refit or budget reassignment. They are sensitivity checks. Resampling holds all training, calibration, measurement error and estimation of the forecast law fixed.

The checks validate scoring conditional on the exported schedules. They do not validate an external measurement, a new acquisition campaign, a causal effect, or generalization beyond the observed study.
