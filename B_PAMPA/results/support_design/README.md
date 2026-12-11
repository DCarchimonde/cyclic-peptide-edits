# B_14 fixed-budget calibration

The [paired effects](paired_effects.csv) are the complete summary returned from a local run of [B_14](https://github.com/DCarchimonde/cyclic-peptide-edits/commit/b464d71fe381835b3f6c89ead5896de197df1a2b). Both series were evaluated over 20 repeated five-fold partitions of backbones. Each binary panel uses two measured variants. Each fold simulates its own calibration budget.

| Series | Parents | Backbones | Random regret | Coverage regret | Random hit | Coverage hit | Partitions with lower coverage regret |
|---|---:|---:|---:|---:|---:|---:|---:|
| Townsend | 636 | 305 | 0.14654 | 0.14038 | 55.46% | 57.15% | 14/20 |
| Kelly | 458 | 185 | 0.21298 | 0.19341 | 52.78% | 55.20% | 15/20 |

These are the two preselected 16-panel comparisons holding the chem_site prior fixed. Regret is the difference between the best and selected log10 PAMPA within the same parent and protocol. At four panels, coverage had slightly higher mean regret in both series. At 32 panels it had lower mean regret in both. The split quantiles reflect sensitivity to reused data. They carry no independent-sample confidence interpretation.

The prior-free calibration achieved similar regret at 16 panels. The evidence supports testing the panel selection rule against diversity baselines and sublibrary holdouts. No external cohort or measured label was added. The source table and evaluation settings are documented in [LOCAL_RUN.md](../../LOCAL_RUN.md).
