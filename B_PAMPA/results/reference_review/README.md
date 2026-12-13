# Fixed measurements and model choice

B43 evaluated 636 Townsend and 458 Kelly parents in 20 repeated five-fold layouts with entire sublibraries held out. Within each study, the initial scores changed while the purchase order stayed fixed. Each decision problem used eight pairs of distinct variants, chosen using the query structures. The primary order was query_trace_binary. The archived report matched 108 of 108 previously recorded values.

Mean regret is the loss in measured log10 PAMPA relative to the best available site. Lower is better.

| Initial score | Townsend before | Townsend after | Kelly before | Kelly after |
| --- | ---: | ---: | ---: | ---: |
| Zero | 0.202445 | 0.136991 | 0.240080 | 0.202035 |
| chem_site | 0.148695 | 0.134683 | 0.237424 | 0.209860 |
| explicit_edit | 0.190204 | 0.144634 | 0.248319 | 0.216020 |
| CycDelta matched refit | 0.172830 | 0.136403 | 0.220000 | 0.199068 |

All four updates reduced mean regret relative to their own starting scores in both studies. The zero arm still uses the structural kernel and observed differences. Before measurement it averages over tied sites. Its comparison with the updated arms isolates the incremental value of the initial scores under this design.

The updated chem_site minus updated zero differences were −0.002308 and +0.007825. The corresponding sublibrary reweighting intervals both span zero. The point estimates favor different methods in the two studies. These results establish neither equivalence nor a universal best starting model. The 20 layouts reuse the same parents. Estimates and intervals are conditional on these data and the chosen acquisition rules.

See prior_effects.csv for contrasts and prior_clusters.csv for conditional uncertainty. The two contrasts against zero have different interpretations. One compares the updated scores directly. The other compares the changes from each method's own initial scores.

## Related literature cases

The B41/B44 predictions were saved before B42 compared them with the log Papp entries in [Thorpe et al. (2024), Figure 2B and Table 1](https://doi.org/10.1039/D4SC02758B). The case definitions were chosen after reading the paper.

- For 4.5 the default chem_site mapping and the Kelly update at 16 both select 4.3 over 4.4, matching the reported 0.29 difference. The initial score gap ranges from −0.1122 to +0.1646 over the checked mappings. The decision depends on the mapping.
- For 5.5 both select 5.3 over 5.4. The reported numerical ordering favors 5.4 by 0.02, smaller than either reported standard deviation. This descriptive flag carries no significance test.

Both parents share a provisional backbone. Neither default choice changed with the primary update. These are retrospective diagnostics with no increase in the independent benchmark count. The frozen B04 case models differ from the out-of-series scores in B43. No literature labels entered kernel fitting.

The original files are retained with checksums in batch_status.json. Restore original line endings for bytewise verification after a checkout that converts CRLF. See [run instructions](../../LOCAL_RUN.md) for the next batch.
