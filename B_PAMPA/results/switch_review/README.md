# When should a measured pair change the selected site?

The B36–B38 tables record a retrospective comparison on two previously analysed studies.
The primary order is query_trace_binary with eight pairs (16 measured variants). Every policy comparison uses the same evaluation parents within a layout. Smaller regret means the chosen site was closer to the best measured site for that parent. Regret is in log10 permeability units.

| Study | Parents | Before updating | Full update | Require agreement after each single-pair deletion | Guard minus full | Layouts favoring guard |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Townsend 2020 | 636 | 0.148695 | 0.134683 | 0.142084 | +0.007401 | 5/20 |
| Kelly 2021 | 458 | 0.237424 | 0.209860 | 0.230765 | +0.020905 | 0/20 |

The deletion check returned to the original choice too often. Across 20 layouts it blocked 1,205 beneficial and 931 harmful changes in Townsend, and 1,233 beneficial and 956 harmful changes in Kelly. These are repeated decisions on the same parents. The guard is retained for comparison only.

- B36 matched 144 archived values. B37 reports paired differences and sensitivity to cluster weighting. The intervals condition on the evaluated studies and layouts.
- B38 evaluated all 256 subsets of each fixed eight-pair purchase across 600 policy-fold combinations. It matched 108 reference values. Pair contributions depend on the other purchases and the held-out outcomes. They cannot guide purchases for the same evaluation set.
- B39 did not yield a verified assay-to-structure panel. Source worksheet extracts are excluded. The original batch manifest retains their file digests.
- B40 lists reconstructed structures and site equivalences from [Thorpe et al., Chemical Science (2024)](https://doi.org/10.1039/D4SC02758B), Fig. 2B. Six positional changes give four distinct products on two related parents. The two cases share one provisional backbone. Missing snapshot matches alone do not demonstrate independence. No assays were added to the benchmark.

## Follow-up

B43 varies the initial model while keeping the measurements fixed. B41, B44 and B42 examine the two related literature cases separately. The case comparison uses the published log Papp column of Table 1 throughout. The site differences of 0.29 and 0.02 are reported separately. The second is smaller than both reported SDs. This is a descriptive flag without a statistical test.

Run instructions are in [LOCAL_RUN.md](../../LOCAL_RUN.md). The public archive retains the returned file contents. For SHA-256 verification after local line-ending conversion, restore the original CRLF line endings where necessary.
