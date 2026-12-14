# How much of the improvement survives uncertain reads?

This retrospective check asks how much the update improves the same fixed NH prior when the true values can differ from the archived reads. Purchases stay fixed at each allocator's original zero-radius list. Only the decision after reading can vary. The eight held-out teams and eight alternative budget caps each receive equal weight. All 192 lists use unit price and the archive's original within-team weighting. Positive gain means less regret.

## From reported values to a numerical stress scale

Eleven distinct items from three reports permit a second calculation from the original numerical scale using the existing source audit. The largest absolute discrepancy from the archive is 0.00650946 log units. Substituting these recalculated numbers **only in evaluation**, with the original decisions fixed, changes mean gain from 0.026155 to 0.025970 for safe, from 0.026129 to 0.025827 for completion and from 0.026311 to 0.025987 for exposure. This checks recording precision. The archive provides no common estimate of experimental error.

As a separate stress scenario, allow **all 46** products to vary independently within that maximum discrepancy and apply the protected update with the same half-width. The tight gain bounds relative to the NH prior and relative to the competing plans are

| Comparison | Lower | Upper |
|---|---:|---:|
| Safe versus prior | 0.023049 | 0.028782 |
| Completion versus prior | 0.022956 | 0.028937 |
| Exposure versus prior | 0.022961 | 0.029245 |
| Safe minus completion | −0.000492 | 0.000430 |
| Safe minus exposure | −0.000644 | 0.000269 |

Gains over the prior survive this stress for each list. Either ordering of safe and each competitor remains possible. A separate check allows only the six Thorpe items to move by their printed SDs. Protection then withholds all updates involving uncertain items and the safe gain is 0.025686. Those SDs describe dispersion and do not define confidence limits.

## How rapidly does protection decay?

| Allocation | Nominal gain | Fixed decision reaches zero | Adaptive guarantee halves |
|---|---:|---:|---:|
| Safe | 0.026155 | 0.054260 | 0.031478 |
| Completion | 0.026129 | 0.052688 | 0.030661 |
| Exposure | 0.026311 | 0.050175 | 0.028972 |

For each allocation, column three gives the first common half-width at which the worst-case mean improvement of its **unchanged zero-radius decisions** reaches zero. For instance, safe has lower endpoint 0.026154948 − 0.48203125 r. Column four allows the protected decision to adjust to r and gives the half-width retaining half of the nominal gain under the sum of the individual menu guarantees. All three allocations admit strictly positive gains in five of eight teams at zero. T8 contributes 43.19% of safe's nominal gain. All eight caps retain positive safe gains for r below 0.05. From 0.05 only two teams contribute and from 0.065 only T8 contributes until the last update disappears at 0.53.

Over the complete half-width range, the tight mean advantage of safe over **both** controls is strictly positive for every allowed true vector only on [0.05, 0.068125). All between-policy differences in this interval come from T8. At r = 0.05 completion still beats safe at one cap throughout the box. This interval is a descriptive consequence of the reported gaps. It cannot select the error allowance for an unseen task.

## Calculation and checks

A positive transfer of prior mass p from a purchased item to the measured leader occurs when their reported gap d exceeds 2r. Touching intervals preserve the prior mass. Its menu guarantee is p times max(d − 2r, 0). Summing weighted guarantees gives a continuous piecewise linear curve. The code works in hundredths of a log unit at the boundaries to preserve exact ties. It verifies the original protected rule at every boundary and an interior point of each segment, covering 30 positions and 14 distinct positive gaps.

Let c sum the weighted probability changes by unique product, including all appearances across menus and budgets. If x contains the read values, the change in expected reward equals the reduction in regret, cᵀx. Under componentwise half-width h the tight endpoints are cᵀx ± |c|ᵀh. Both endpoints are attained by choosing each shift according to the sign of its coefficient. Unread products have zero coefficient in that decision. For paired comparisons use the difference of the coefficient vectors, so an item common to both receives one true value. Opposing transfers on a shared item can cancel. This accounts for the small difference between the summed menu guarantee and the tight lower endpoint.

Run from B_PAMPA with assertions enabled. The first command uses the included centered numerical differences. The optional second command recreates them with the documented source files.

~~~sh
python scripts/protected_sensitivity.py --out runs/sensitivity
python scripts/protected_sensitivity.py --from-archive --out runs/sensitivity-rebuilt
diff -rq runs/sensitivity runs/sensitivity-rebuilt
~~~

- **centered.csv** provides opaque slot IDs, differences from the first read in each source in hundredths, and source-precision shifts in log units. Centering cancels in every comparison.
- **profile.csv** gives each segment [left, right). For r in that interval use center ± r × loss_slope. The menu guarantee uses center − r × cell_slope. Recorded endpoints, counts and leave-one-team diagnostics are evaluated at left.
- **paired.csv** applies the same convention to allocation differences. The root column marks a tight endpoint crossing zero within a segment. Cap counts require strict signs under every shift at left.
- **thresholds.csv** gives the three thresholds per team, cap and overall. Teams T1–T8 follow the sorted archive team keys. Blank thresholds indicate no initial gain.
- **source_checks.csv** separates the observed precision substitution from two hypothetical boxes. In the precision row only, adjusted columns use the recalculated evaluations. Its protected columns also use each absolute discrepancy as an exploratory, retrospective width. Fixed columns retain the original decisions. Other scenarios keep the archive center for evaluation.
- **checks.json** records counts and the largest discrepancy from archived baseline, regret, hit, changed-menu counts and gain, below 5 × 10⁻¹³.
