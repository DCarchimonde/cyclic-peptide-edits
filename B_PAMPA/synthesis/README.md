# When do incomplete molecular screens improve candidate selection?

[Research article · 18 pages](paper/Manuscript.pdf) · [Supplement · 40 pages](paper/Supplement.pdf) · [Reproduction instructions](REPLAY.md) · [Figures 1–5](paper/figures.py) · [Figures 6–8](paper/advance_figures.py) · [中文导读](advance/RESULTS_ZH.md)

Research draft dated 14 December 2026. The analyses use published outcomes. No new assays or laboratory expenditures are reported. Author and submission declarations remain outside this research draft. The [historical input revision](https://github.com/DCarchimonde/cyclic-peptide-edits/tree/4b9458f7fbee015755ee25e45d48003724e9776c/B_PAMPA) supplies the molecular graph, earlier budgets and source audits.

## Main result

The value of using incomplete results on a fixed list can be isolated by leaving all purchases unchanged and updating only fully measured groups in one arm. The sign of this difference is guaranteed for the protected rule when choosing and scoring on the same point readings. Its magnitude, reproducibility on a second read and the merit of purchasing that list are separate questions.

| Question | Evidence | Location |
|---|---|---|
| How many alternatives exist? | 4,322 single edits and 583 complete double-edit comparisons. Only 23 parents permit a two-read incomplete comparison among doubles. | [S1–S2](archive/README.md) |
| What can an indirect reference resolve? | Two mixed-duration choices were removed from both roles. The corrected historical comparison has 21 choices and 42 products. | [S3–S6](archive/archive.tex) |
| How should a known leader affect a panel? | Sharp two-class lottery with 240 numerical checks. | [S7](geometry/geometry.tex) |
| Can adaptive acquisition improve uniform protection? | An ordinal reduction and equality with the static optimum under explicit structural conditions, including all 64 historical cases. | [S8](theory/README.md) |
| Should we acquire references when targets are accessible? | At equal prices neither joint rule acquired any reference under the NH prior. | [S9](reference/METHODS.md) |
| How much value comes from partial groups? | On fixed historical lists the mean moved from 0.011094 to 0.009757. Only three decisions contributed. | [S10](geometry/price.tex) |
| Does a second read preserve the benefit? | The result depends on the error model. The public cross-report site panel has only one backbone. | [S11](robust/METHODS.md) |
| Does updating after each read help? | A comparison with a static twin can favor adaptation even when an integrated static design performs better. | [S12](adaptive/METHODS.md) |
| Does flexible allocation transfer? | Lower regret on three exploratory properties. | [S13](transfer/METHODS.md) |
| What happens on a further endpoint? | Lower regret than whole-group purchasing in one of three retention files. The earlier and corrected manifests preserve identical plans. | [S14](retention/README.md) |
| How strong is the direct benchmark? | Exhaustive average-variance minimization reproduced greedy V in all 64 cases. | [S15](transductive/README.md) |

## New comparisons and proofs

[Sections S16–S24](advance/README.md) connect a worst-case cost to a directed forest, show when feedback cannot improve the optimal guarantee, and compare that objective with expected gain. Forest allocation lowered modeled risk and increased mean observed regret in each of six follow-up tasks. The order-only swap largely removed the discrepancy.

The original predictor tied on every positional choice. With a positional ridge predictor, all-subset expected gain gave mean regret .05794 versus .17760 for complete groups in 79 solubility choices. The ranking reversed in 378 partitioning choices (.05918 versus .05479). These post-score comparisons and the [replay tables](advance/positions/bridge/) include the plans that lost. The two archives share 172 products.

A separate analysis of repeat uncertainty changed the smallest qualifying count among 16 plans from 39 to 34 at a stipulated radius of .05. It increased mean nominal regret on the same 34-product list. The 20 cyclic peptide permutations in S22 contribute a representation check. They do not expand the 21-choice methylation comparison.

## Verification

Run the following from B_PAMPA in the full repository.

~~~sh
bash synthesis/advance/check.sh
~~~

The command checks the saved results including the extensions and 14 upstream source files. [Extension replay](advance/README.md) covers the additional endpoints. [REPLAY.md](REPLAY.md) includes full numerical replay, data sources, dependencies and the commands for rebuilding both documents. The visual comparisons are produced directly from the CSVs and archived structures.

All monetary ratios, loss thresholds and uncertainty radii are scenarios. The additional endpoints use equal-formula groups, which address a different task from selecting a modification of one cyclic peptide. Plans and their internal hashes document the workflow without providing independent blinding. A formal assessment of theoretical priority and prospective experimental utility remains open.
