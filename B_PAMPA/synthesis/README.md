# When do incomplete molecular screens improve candidate selection?

[Research article · 13 pages](paper/Manuscript.pdf) · [Supplement · 24 pages](paper/Supplement.pdf) · [Reproduction instructions](REPLAY.md) · [Figure code](paper/figures.py)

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

## Verification

Run the following from this folder in the full repository.

~~~sh
python -B verify_all.py --upstream
~~~

The command checks the saved results and 14 upstream source files. [REPLAY.md](REPLAY.md) includes full numerical replay, data sources, dependencies and the commands for rebuilding both documents. The visual comparisons are produced directly from the CSVs and archived structures.

All monetary ratios, loss thresholds and uncertainty radii are scenarios. The additional endpoints use equal-formula groups, which address a different task from selecting a modification of one cyclic peptide. Plans and their internal hashes document the workflow without providing independent blinding. A formal assessment of theoretical priority and prospective experimental utility remains open.
