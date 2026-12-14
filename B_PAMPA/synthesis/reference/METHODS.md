# Sequential allocation between references and targets

This retrospective analysis extends the reference-only knowledge gradient and fixed-prefix joint allocator to a model in which every paid contrast can inform every remaining choice. The earlier comparisons are in [reference baselines](../../results/value/baselines/BASELINES.md) and [joint purchases](../../results/value/BUDGET_PROTOCOL.md). See [the analysis sequence](PROTOCOL.md) for the saturation correction. The first analysis of these historical labels predates this study.

## Results at equal unit prices

| Policy | Mean loss | Hit probability | Products paid per team and cap |
|---|---:|---:|---:|
| Free NH ranking | 0.037203 | 0.65984 | 0 |
| Reference knowledge gradient | 0.037209 | 0.75998 | 9.000 |
| Reference variance reduction | 0.040512 | 0.71875 | 9.000 |
| Joint or direct knowledge gradient | 0.006567 | 0.94748 | 4.000 |
| Joint or direct variance reduction | 0.005174 | 0.95182 | 4.016 |

The two joint rules never selected a reference at equal prices after removing purchases made after all targets were measured. Variance reduction had lower team-average loss than the knowledge gradient on two teams and tied on six. Only Sherbrooke at cap 10 had a spend mismatch across the two direct rules. Tightening this cap to eight to equalize actual counts preserved the direction. This post hoc sensitivity is descriptive since tightening depends on realized purchases. Higher price ratios are reported separately. At ratio two, the joint knowledge gradient bought both types of measurements in 5 of 64 team–cap cases. Its mean loss of 0.013633 was slightly lower than 0.013869 with direct-only access, but higher than direct variance reduction at 0.011586.

## Model and evaluation

The historical input is frozen at the B_PAMPA state of 4b9458f. Code reads the strict-pricing input files, the source-audit mapping of flat backbones and two historical Python modules. Source ascertainment and exclusions are described in [the source audit](../../results/closure/source_audit/README.md). We remove both Ly contrasts with mixed incubation times from the target and reference pools. The principal analysis uses 42 products in 21 groups from ten reports and eight teams. We repeat it with a flat prior and omit all Ly groups as a separate NH sensitivity. No price or mean was fitted to the held-out teams. Other teams provide charged reference candidates. There is no flat-backbone overlap across these roles within a run.

The shared kernel, repeated-product mapping, calibration and prior come from [the corrected direct comparison](../../results/closure/strict_pricing/README.md). On target slots, project scores onto unique products within shared-product components by pseudoinverting the within-choice centered incidence matrix. References retain their slot scores. This projection changed no initial within-choice contrast by more than 1.2e-15. Unlike the earlier direct comparison, all subsequent Gaussian conditioning is joint across components and may change an unrevealed product's predicted rank.

The decision maker sees only purchased differences. A reference action selects two products from an outside binary choice, at most one such contrast per reference backbone. A target action pays for a first pair in one connected component or adds a product there using a paid anchor. Within each replay, shared products are billed once. Caps apply per team. Eight caps from 2 to 16 in steps of 2 describe alternative replays of the same outcomes. The next action maximizes a one-step criterion per unit cost, with scores rounded to 14 decimals and first-in-order resolution of ties. A standard run stops at target saturation or when the remaining budget cannot buy an action.

The [technical supplement](reference.tex) gives the formulas and stopping argument. The [correlated Gaussian knowledge gradient](https://doi.org/10.1287/ijoc.1080.0314) uses the analytic expectation of a maximum after one observation. The V comparator uses the average reduction in within-choice pairwise variance, weighted by choice. This is a greedy transductive criterion, distinct from the fixed-confidence algorithm of [Fiez et al. (2019)](https://papers.neurips.cc/paper_files/paper/2019/hash/8ba6c657b03fc7c8dd4dff8e45defcd2-Abstract.html). Neither comparison claims global optimality. Scores within 1e-7 of the highest score share recommendation probability equally. The analysis gives equal weight within each backbone, then over backbones in each source, sources in each team, teams and caps. Repeated caps and overlapping pools preclude interpreting the 64 runs as independent studies.

Historical log readings supply both paid contrasts and evaluation values. There is no repeat guarantee. Two secondary readouts use the same target lists. The complete-only readout retains the original ranking unless a choice has all its products measured. The protected readout transfers initial probability only among observed alternatives. Neither readout makes posterior predictions from purchased references. At equal prices the V target lists give 0.010151 under complete-only and 0.009103 under protected use. Both exceed 0.005174 from joint conditioning. These are different readout assumptions, with different robustness properties.

## Optional stopping

We also assess the first history where the best knowledge-gradient rate is at most a penalty of 0.001, 0.01 or 0.03 log units per cost unit. Only already available data enter this decision. Evaluating a prefix retrospectively gives the same stopping decision as terminating that path online. Histories without an affordable action, including target saturation, are marked exhausted. Otherwise, the all-feasible-contrast Gaussian upper bound labels the stop as bounded if it cannot beat the cheapest action cost times the penalty, within 1e-12. Other early stops are unresolved. This criterion assumes the Gaussian working model and exact purchased contrasts.

At price ratio two and penalty 0.001, all nine shortened runs met the bound. Regret remained at 0.013633 while spend fell from 6.125 to 5.84375 per replay. At equal prices and penalty 0.01, ten of eleven shortened runs had higher loss and none of the eleven met the upper-bound test. A cost unit is a hypothetical reference price. No financial saving was observed.

## Replay

Use the versions in B_PAMPA/requirements-reference.txt with assertions enabled. No downloads beyond the repository and Python dependencies are needed. From B_PAMPA run

~~~sh
python -B synthesis/reference/replay.py --out runs/reference_recheck
python -B synthesis/reference/verify.py --out runs/reference_recheck
~~~

Every paid posterior is checked against a batch solve. The independent replay masks all unbought slots and uses absolute archival readings instead of centered integer ticks. It reproduces 1,920 primary acquisition paths, losses and hits. Numerical quadrature independently checks 32 Gaussian upper-envelope values. Input hashes normalize line endings.

- results/summary.csv, teams.csv, budgets.csv and cells.csv retain all 7,680 standard policy cases. The direct/refs fields count products. The mixed field indicates use of both purchase types. The complete and protected fields are readout losses.
- results/purchases.csv records each paid primary action, including the paid anchor for an extension. Units for rate differ between KG and V. The upper field is supplied for joint KG only.
- results/stopping.csv and stop_summary.csv contain hypothetical penalty results. The net gain equals the change in full-policy regret plus the penalty times spending avoided, expressed in log units.
- results/paired.csv uses all 6,435 eight-team bootstrap count patterns with multinomial weights. Percentile endpoints are descriptive and unadjusted. Reference pools remain fixed. results/equal_spend.csv tightens the direct comparison at equal prices. results/checks.json and input_hashes.json record numerical and provenance checks.
