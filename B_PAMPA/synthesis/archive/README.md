# Supplementary evidence from the earlier edit and reference studies

The six sections of [archive.tex](archive.tex) connect the original single-edit graph, double edits, reference allocation, linear-information results, recuration and two additional molecular tasks. The historical source of record is the [B_PAMPA snapshot at 4b9458f](https://github.com/DCarchimonde/cyclic-peptide-edits/tree/4b9458f7fbee015755ee25e45d48003724e9776c/B_PAMPA). The two-read analysis for double edits is an exploratory addition to that snapshot.

## Local checks

Run from B_PAMPA with the repository requirements available. The verification uses the Python standard library and imports the archived square routines, which import RDKit. No download is required.

```sh
python -B synthesis/archive/verify.py
python -B synthesis/archive/double.py
python -B synthesis/archive/double.py --out runs/new_double_check
```

The first command verifies selected denominators and recomputes group means, budget averages and team summaries. It checks the archived counts for the earlier geometric optimizations and runs the second command. It does not retrain neural models or repeat the historical optimization searches. The second command re-enumerates atom-aligned squares, scores all alternative pairs exactly and rebuilds the resampling range. It compares all three derived tables after newline normalization. The optional third command writes them to a fresh directory.

## Data lineage

| Analysis | Inputs relative to B_PAMPA | Interpretation |
|---|---|---|
| Chemical graph | [edits](../../results/pairs/edits.csv), [summary](../../results/pairs/summary.json), [model rows](../../results/model/predictions.csv) | 4,322 reversible edits before alignment and 4,272 shared prediction rows per method. |
| Model controls | [fixed test](../../results/references/comparison_by_group.csv), [series holdout](../../results/references_series/comparison_per_parent.csv), [CycDelta exposure](../../results/references/overlap_by_split.csv), [ncAA exposure](../../results/references_series/ncaa/phase2_exposure_by_series.csv), [solvent descriptors](../../results/conformation/metrics.csv) | The label-trained weights and representations have different kinds of exposure. |
| Double edits | [square enumeration](../../scripts/measured_squares.py), [grouping by product](../../scripts/square_selection.py) | Products must be reachable under both orderings with compatible atom maps. Each four-corner contrast uses one assay protocol. |
| Paired query swap | [point estimates](../../results/transfer_review/swap_effects.csv), [conditional intervals](../../results/transfer_review/swap_clusters.csv) | Earlier trace criterion with both folds excluded. The agreement criterion was developed later. |
| Agreement selector | [orders and scores](../../results/reliability_design/leading), [individual contrasts](../../results/structure_strata/effects.csv), [protocol holdouts](../../results/protocol_generalization), [panel reuse](../../results/locked_transfer/means.csv) | The cost-zero summary row in the development results denotes the mean over the eight positive budgets. |
| Cross-team estimates | [reviewed exact subset counts](../../results/multicentre/reviewed/optimality.csv), [time audit](../../results/closure/source_audit/results) | The 323,299 subsets refer to the original 23 decisions. The revised primary cohort excludes the two Ly comparisons with mixed durations, leaving 21. Dropping all of Ly leaves 20. |
| Geometry | [legacy geometry](../../results/frontier/geometry), [calibration ceiling](../../results/frontier/calibration/ceiling.csv), [calendar scores](../../results/frontier/transfer/primary.csv), [sign programs](../../results/frontier/cap/checks.json), [synthetic checks](../../results/frontier/orthogonal/checks.json) | The original temporal and geometric analyses retain their original reference banks. Their feature-space risks and measured regrets have different units. |
| Other choice definitions | [six-source equal-formula sets](../../results/value/FORMULA_RESULTS.md), [FreeSolv](../../results/value/freesolv/FREESOLV_RESULTS.md), [the planning bound](../../manuscript/value.tex) | Read allowances, actual reads and outcome definitions differ between tasks. |

## Double-edit decisions

[Per-parent rows](double_by_parent.csv) give the parent, source, protocol, backbone and identifiers of each double. These identifiers match the parent and variant fields of the source edit table. [Grouped estimates](double_summary.csv) describe the 73 decisions and separate the 50 binary from the 23 larger choices. The 23 larger choices concern 22 backbones. They are unrelated to the count of 23 single-edit choices in the original historical transfer table.

The analysis assumes the measured parent and required single edits are already known. Existing records determine the eligible candidate universe. Predictions and orders use only the single-edit inputs. Replacing every double label with a constant preserves the acquisition decisions in the larger subset. The test script also checks that no double lies in the parent or single set of that subset. Reading two highest additive scores uses 46 of 70 double outcomes. These are retrospective observations with no evidence of acquisition costs or independent repeat runs.

For the additive prior we split initial probability uniformly over maximal scores. The two highest predictions define the pair with greatest summed forecast. Exact ties in this sum receive equal weight. A random challenger means choosing a prior leader uniformly and then any other eligible product uniformly. A random pair is uniform over all unordered pairs. Every allocation uses the same protective update. A measured donor transfers its probability to the winner only if the observed advantage exceeds twice the common half-width. Columns with suffixes r05 and r10 use 0.05 and 0.10 log-unit half-widths. These assumed separations do not perturb the readout used for scoring.

[The paired range](double_bootstrap.csv) uses the top-two minus random-challenger difference, retaining each backbone's parents together. Draw 22 backbones with replacement and average over all parents including multiplicities. The endpoints are the 500th and 19,500th ordered estimates in 20,000 draws with seed 20261214. Intervals are descriptive given the inherited panel and observed readings.
