# Transfer to four-way algorithm selection

The original panel ordering and greedy D-opt have essentially tied mean log regret in this test. The change of ordering relative to greedy after one source deletion is larger than the reported gap. The result supports a limited claim about portability of the procedure to a separate decision domain. No chemical measurement enters this comparison.

## Benchmark

[Tierney and Malitsky, LION 2015, pp. 17–22](https://doi.org/10.1007/978-3-319-19084-6_2) benchmark four parameterizations of two search algorithms. Their Figure 3 identifies 527 training instances and 547 test instances, including generated examples related to the training families. They filtered out trivial and universally unsuccessful problems. The [ASlib release](https://github.com/coseal/aslib_data/tree/551b22beef8df17de59286b4822ef720e0aa4d6f/CPMP-2015) records actual solver results on benchmark instances. The data cannot establish performance at an operating terminal.

The original 16 features precede the authors' latent feature analysis. Training and test IDs are disjoint. None of the full 22-feature vectors coincides across splits. Training instance cv_data4-4-33 and test instance tdata-4-4-19 agree on the 16 features used in the primary evaluation, but differ on three additional features. Four rows within the test set repeat previous 16-feature vectors. These checks cannot verify the uniqueness of every underlying arrangement from feature summaries.

Of 547 targets, 544 have a unique fastest solver. Splitting ties evenly, the four options win 19.20%, 19.10%, 45.52% and 16.18% in the alphabetical order recorded in audit.json. No solver wins a majority. The solver selected on all training runs has the largest hit fraction but incurs large losses when it fails. Of 2,108 training runs, 371 reached a memory limit and 211 timed out. Of 2,188 test runs, 36 reached a memory limit and 183 timed out.

## Primary results

Log regret is excess log₁₀(1 + PAR10 in seconds) relative to each target's fastest solver. The raw excess PAR10 is a separate outcome. Hits count every tied fastest solver as correct. Acquisition costs count the two source runs per purchase and use 3,600 seconds for each failed run as recorded in the archive. This proxy may overstate elapsed times for memory failures. The mean is over eight budgets, ten candidate banks and 24 solver assignments on the same 547 targets.

| Policy | Mean log regret ↓ | Excess PAR10 in seconds ↓ | Hit fraction ↑ | Mean acquisition cost in seconds |
|---|---:|---:|---:|---:|
| Leading | 0.655846 | 3,760.85 | 0.2861 | 10,998 |
| Greedy D-opt | 0.655812 | 3,563.46 | 0.2797 | 14,371 |
| Exchange D-opt | 0.689961 | 4,076.86 | 0.2967 | 13,048 |
| Uniform | 0.692818 | 3,652.38 | 0.2514 | 0 |
| Single solver from all training runs | 0.842156 | 5,910.36 | 0.4570 | 2,455,668 |
| Single solver from current bank | 0.762126 | 4,771.10 | 0.3750 | 245,567 |
| Single choice from leading purchases | 0.725060 | 4,097.97 | 0.2711 | 10,998 |
| Single choice from greedy purchases | 0.721425 | 4,072.68 | 0.2717 | 14,371 |
| Single choice from exchange purchases | 0.754987 | 4,534.78 | 0.2825 | 13,048 |

Leading underperforms both D-opt controls at one and two pairs. At three pairs it outperforms exchange alone. It has lower log regret than both controls at four through eight pairs. The protocol averages all eight budgets. In raw excess PAR10, greedy D-opt and uniform choice outperform leading.

Leading has lower mean log regret than greedy in four of ten banks and than exchange in five. Test strata differ. On the 163 BFT instances, greedy wins among the three panels. On the 257 digit-prefixed and 127 tdata instances, exchange wins. These subgroup analyses reuse the original common order for all test instances. The three panels use the same acquisition counts with different elapsed-time costs.

The alphabetical solver assignment alone gives 0.60010 for leading, 0.61716 for greedy and 0.67081 for exchange. Leading has lower log regret in 13 of 24 solver assignments versus greedy and 18 of 24 versus exchange. Averaging these assignments avoids favoring an arbitrary name order. As an additional sensitivity, removing the matching 16-feature training instance from bank six and recomputing that bank yields means of 0.655595, 0.655839 and 0.689953 respectively. The all-training comparator is fixed in this check.

## Reproduction

Use requirements-reference.txt from B_PAMPA. The first command fetches six pinned files only when missing and checks their SHA-256 hashes. Omit --download for offline use with a populated cache. The second command checks saved schedules without rerunning allocation. Replace the orders path with a published orders.csv to reproduce those particular decisions. Symmetric solver slots create tied geometric objectives, so an allocation rerun on other numerical libraries can choose a different order.

~~~sh
python scripts/cpmp_transfer.py --download --cache cache/cpmp --out runs/cpmp
python scripts/cpmp_transfer.py --cache cache/cpmp --out runs/cpmp_replay --replay runs/cpmp/orders.csv
~~~

* estimates.csv records the full table. banks.csv, budgets.csv, assignments.csv and strata.csv each resolve one grouping. Assignment zero is alphabetical and subsequent indices follow lexicographic permutation order.
* orders.csv gives the training ID and two zero-based solver slots for each step. The rebuild flag identifies a sensitivity order. drop_collision.csv contains the sensitivity summaries.
* audit.json records provenance, coverage and checks. Direct predictions using the product-kernel identity agreed to within $10^{-14}$ across all assignments. The original public decoder also matched under alphabetical ordering. A fresh allocation run and a frozen-schedule replay produced byte-identical output tables on the same platform.
