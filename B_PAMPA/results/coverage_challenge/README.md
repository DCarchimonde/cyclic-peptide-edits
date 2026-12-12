# Coverage and reuse of measured site menus

These are the returned summary files for the B_22–24 run of [3eb6483](https://github.com/DCarchimonde/cyclic-peptide-edits/commit/3eb6483fe8141026edf0d207bb05867a5782140f). The run reproduced 640/640 archived checks. The main analyses use 20 additional layouts of the same two studies. Each study has five purchase blocks in each layout, keeping each sublibrary intact. The primary budget is 16 variant measurements **per block**. Each purchase covers all observed site options for its parent.

Mean regret is the observed log10 PAMPA gap between the best available site and the selected site. Negative differences favor the first policy. The two study populations comprise 636 and 458 rankable parents.

| Contrast | Evaluation set | Townsend Δregret | Kelly Δregret | Layouts with lower regret (of 20 each) |
|---|---|---:|---:|---|
| B_22 reuse vs frozen choice on the same coverage purchases | Unpurchased parents | −0.018354 | −0.034128 | 20, 19 |
| B_23 gap-weighted coverage vs matched prediction margin, both with reuse | All parents | −0.015537 | −0.018926 | 16, 18 |
| B_24 reuse excluding donors from the query sublibrary and backbone vs frozen choice | Unpurchased parents | −0.009716 | −0.024633 | 16, 19 |

## What accounts for the B_23 difference?

With direct answers alone and frozen choices elsewhere, the coverage policy had slightly higher overall regret (+0.001745, +0.002521). The additional contrast attributed to reuse was −0.017282 and −0.021447. The two terms sum to the full policy difference before rounding. Top-site hit rates increased by 1.71 and 3.37 percentage points. Uniform coverage had lower regret than gap-weighted coverage on Kelly (0.183064 vs 0.187497) and higher regret on Townsend (0.129378 vs 0.123472).

## Scope and reproduction

Use `python run_b.py coverage-challenge --threads 2` from B_PAMPA. See the primary rows in coverage_summary.csv, coverage_equal_cost.csv, and coverage_transfer.csv. The code hashes, input fingerprints and seed are in coverage_plan.json. batch_status.json lists the SHA-256 digests as returned on Windows. CSV line endings may differ on checkout.

The policy was motivated by earlier work on these studies. Repeated layouts are correlated sensitivity checks. The library omission analysis removes evaluation rows while retaining the fitted decisions. Primary budgets count measured option records and the audit in B_25 checks identity overlap. B_26 changes the feasible purchase set for every method. These results describe a retrospective measurement design exercise. No independent experimental validation is implied.
