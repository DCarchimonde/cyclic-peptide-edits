# Study overlap and reuse of measured site menus

Run `python -X utf8 run_b.py evidence-batch --threads 2` from B_PAMPA. These are the summary files produced on the user's machine with [0019d98](https://github.com/DCarchimonde/cyclic-peptide-edits/commit/0019d9874b57a8dac82c03f1cb15269a13c5a49c). Filename prefixes B20_ and B21_ replace the corresponding directory names in the returned archive. Files are byte-preserved. The two done.json records include hashes of larger local tables kept outside this repository. No new assays were performed.

## B_20 · Structural overlap

The starting point was the advantage of a same-study donor set on B_18. Here the external query_trace set stays fixed. Local donor panels are matched without assay values. Both structural calipers must hold in all 20 draws for a sublibrary to enter the primary subset. Differences below are matched local minus external. Regret measures the log10 PAMPA loss relative to the best measured site. Lower is better.

| Study | Included parents | Included sublibraries | Regret change | Hit rate change | Range after omitting one sublibrary |
|---|---:|---:|---:|---:|---:|
| Townsend | 533/636 | 29/36 | −0.02254 | +3.89 pp | −0.02683 to −0.01436 |
| Kelly | 35/458 | 2/19 | −0.00166 | −2.00 pp | −0.02261 to +0.03381 |

Matching changes both the donors and the target population. The residual contrast in Townsend cannot be attributed to assay conditions alone. Kelly has too little common support for a broad claim. See B20_overlap_summary.csv, B20_overlap_balance.csv and B20_overlap_signs.csv. The sign-flip diagnostic spans all parents. Its quantiles describe the perturbation distribution.

## B_21 · Same purchases with and without residual correction

Each study has five purchase blocks. At the focal cap of 16 variant measurements per block, each policy buys whole menus. On the remaining parents, the frozen rule is compared with an update estimated from within-parent contrasts on purchased menus with other backbones. The two arms in each row purchase the exact same menus.

| Selection rule | Study | Remaining | Frozen regret | Updated regret | Change | Hit rate change |
|---|---|---:|---:|---:|---:|---:|
| direct_margin (primary) | Townsend | 602 | 0.14497 | 0.15703 | +0.01206 | −1.16 pp |
| direct_margin (primary) | Kelly | 420 | 0.23855 | 0.23167 | −0.00688 | −0.24 pp |
| cover_gap (exploratory) | Townsend | 596 | 0.15218 | 0.13559 | −0.01659 | +4.36 pp |
| cover_gap (exploratory) | Kelly | 418 | 0.23679 | 0.20514 | −0.03165 | +4.55 pp |

The primary comparison is mixed. Its leave-one-block ranges cross zero in both studies. For cover_gap the ranges are −0.01998 to −0.01479 and −0.06346 to −0.01036. In Kelly, the direction reverses at caps 4 and 8. Comparing policies requires care because they resolve different queries and may spend different amounts. The positive exploratory rows motivated B_22–24. Repartitioning these two studies can stress-test robustness but cannot supply independent validation.

B20_overlap_replay.csv and B21_reuse_replay.csv document 8 and 80 checks respectively. B21_reuse_summary.csv covers the whole grid. B21_reuse_blocks.csv is the per-block reference for B_22. The 20 repeats average ordering or tie variation where present. Deterministic choices repeat unchanged.

