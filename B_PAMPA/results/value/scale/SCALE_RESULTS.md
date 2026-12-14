# Paying for decisions in larger development batches

The two reports form **retrospective development experiments**. Each report served once as the target, with its prior fitted only on the opposite report. Earlier work on both reports chose the NH representation, and the reports share investigators. The budgets below are counts of distinct archived products within a report. The exercise assumes exact readout of the archived response and a unit price. It cannot establish a prospective laboratory saving.

## Complete menus

The 636 Townsend menus used 1,357 option slots but just 1,195 distinct product records. The 458 Kelly menus used 979 slots and 773 products. Buying one product supplies every menu that uses it. There were 202 and 115 top ties, respectively. Mean prior regret for tied versus uniquely ranked menus was 0.1681 versus 0.1360 in Townsend and 0.2225 versus 0.1602 in Kelly. A decision tie alone omits the opportunity to complete several menus from the same products.

At one quarter of full cost, the fixed primary comparison of calibrated weights against maximum coverage gave opposite results in the two directions. The donor-calibrated policy reduced regret by 10.14% relative to maximum coverage in Townsend and increased it by 3.29% in Kelly. Giving protocols equal weight preserved both signs. The smaller-gap weighting reduced regret by 2.84% and 2.35% against maximum coverage at this budget. It lost to coverage on Kelly at other budgets, including one half.

| Complete-menu policy | Townsend menus completed | Townsend regret | Kelly menus completed | Kelly regret |
|---|---:|---:|---:|---:|
| Prior alone, zero purchases | 0 | 0.146221 | 0 | 0.175819 |
| Random traversal | 150.66 | 0.112370 | 101.61 | 0.136854 |
| Ascending gap traversal | 142.41 | 0.108484 | 99.22 | 0.126764 |
| Descending gap traversal | 144.34 | 0.121117 | 131.84 | 0.122539 |
| Prefer ties, exact | 149 | 0.108751 | 109 | 0.125015 |
| Maximum coverage | 230 | 0.111788 | 180 | 0.106296 |
| Smaller gap, exact | 230 | 0.108614 | 180 | 0.103802 |
| Larger gap, exact | 230 | 0.116631 | 175 | 0.113636 |
| Donor calibrated, exact | 230 | 0.100449 | 170 | 0.109790 |

All paid rows in this table spent 298 or 193 product measurements. Each row averages over its specified tie breaks or random orders. Regret is the equal-menu mean difference from the highest recorded log10 response. The full curves contain all nine budgets, alternative protocol weighting and expected hits.

## Allowing partial reads

A second, exploratory experiment included every subset of purchased products in each shared-product component. The maximum component size was three in Townsend and six in Kelly. The optimizer evaluated 2,668 and 1,992 local subsets. It used a working-model lower bound on the gain, as described in PARTIAL_PROTOCOL.md. No unbiasedness or realized lower-bound claim follows from optimizing that model.

The comparison below holds purchases fixed. The full-only column uses new measurements only when a menu is complete. Partial use also moves the prior mass of measured options onto the best measured options. For measured set S, the realized gain in expected response is the sum over measured i of the prior mass on i times the best measured response minus response i, with the difference taken before multiplication. The gain is zero for empty S. Each term is nonnegative. The guarantee compares the same menu and its original decision on fixed responses. It does not compare alternative allocations or hold for unobserved true responses under arbitrary measurement noise.

| Fraction | Townsend full only | Townsend partial | Kelly full only | Kelly partial |
|---|---:|---:|---:|---:|
| 1/4 | 0.105577 | 0.105577 | 0.114072 | 0.111277 |
| 1/3 | 0.091119 | 0.082235 | 0.104956 | 0.101594 |
| 1/2 | 0.066651 | 0.052060 | 0.081004 | 0.073614 |
| 3/4 | 0.048381 | 0.028082 | 0.058854 | 0.045066 |

At half cost partial use strictly helped 15 incompletely measured Townsend menus and 11 Kelly menus. Total regret fell by 64.40% and 58.13% from the zero-purchase prior. These reductions include all completed menus. Maximum coverage with partial use yielded 0.080293 and 0.069395 at half cost. The new allocation performed better on Townsend and worse on Kelly. At three quarters of Kelly cost even random traversal with partial use slightly outperformed it, 0.043392 versus 0.045066. The partial-use benefit at fixed purchases is the most transferable finding.

## Reproduction

Run from B_PAMPA with the reference environment, study data, and the accompanying free-prior checker on the script path.

~~~sh
python scripts/batch_scale.py --out runs/scale
python scripts/partial_scale.py --out runs/scale
python scripts/check_scale.py --source runs/scale --out runs/scale/check_scale.json
~~~

The whole-menu and partial scripts use source-ordered seeds 20261214 and 20261215 for the controls. The partial optimizer sums binary64 contributions exactly using their common power-of-two denominator. It breaks objective ties by full coverage count, then lower cost, then deterministic enumeration. The emitted orders list product identifiers at each capacity separately. The chosen sets need not be nested.

A clean repeat produced identical files for both policy scripts. The independent checker reconstructs responses, recomputes fingerprints, fits the prior through augmented least squares, finds components through a separate graph implementation, and uses direct enumeration and an alternative Gaussian calculation. It verified 18 coverage optima, 18 partial-bound optima and explicit probability updates for 9,846 menu decisions, with maximum aggregate discrepancy below 5 × 10⁻¹³. The production scripts also checked 7,571,574 menu decisions including repeated randomizations of all controls. The largest apparent increase over prior regret was below 5 × 10⁻¹⁶. Those repeated computations are computational checks on 1,094 menus.
