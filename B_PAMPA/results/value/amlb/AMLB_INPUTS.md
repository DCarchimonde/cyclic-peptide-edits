# Inputs for the cross-domain test

All records come from the public [AMLB results site](https://openml.github.io/automlbenchmark/results.html) and the [AMLB results repository](https://github.com/PGijsbers/amlb-results/commit/43a87ff4c44f847f5c785ca1c8714c8e9ddfb7f0). The data owner labels 2021Q3 as a cleaned release. In 2023Q2 one failed AutoGluon row has no accuracy and is discarded, leaving one successful row per task and fold. The main endpoint uses reported classification accuracy on distinct fold indices. Each archived duration includes the time measured by AMLB for one recorded run. The analysis does not download training datasets or redistribute individual score files.

| File | Bytes | SHA-256 |
|---|---:|---|
| [metadata.csv](https://raw.githubusercontent.com/PGijsbers/amlb-results/43a87ff4c44f847f5c785ca1c8714c8e9ddfb7f0/data/metadata.csv) | 9,075 | 0ba684ba778794b316f384a286dc41c9ce4c5c5d678f876032249c4de68d8f04 |
| [amlb_2021Q3.csv](https://raw.githubusercontent.com/PGijsbers/amlb-results/43a87ff4c44f847f5c785ca1c8714c8e9ddfb7f0/data/amlb_2021Q3.csv) | 5,551,849 | 3d48f5b8ffa836c34fd9741d970ab64704f945bdbe957b053577a1bd9ff4725c |
| [amlb_2023Q2.csv](https://raw.githubusercontent.com/PGijsbers/amlb-results/43a87ff4c44f847f5c785ca1c8714c8e9ddfb7f0/data/amlb_2023Q2.csv) | 5,963,739 | a2b2f50a9938d42819cadb8666932eea7191de2c22042499f4851c6d278a6622 |

The script amlb_transfer.py checks these hashes on every call and downloads missing files only if given --download. The optional NPZ is a temporary local input for further analysis. It contains the 142 by 142 option kernel K, 142-value accuracy vectors y (folds 0–4), y_eval (folds 5–9), and y_all, measured durations in seconds for each half, integer option pairs, and the 71-entry Boolean reference_mask. The 36 references precede all 35 targets. In the primary pairing the first option is AutoGluon_benchmark. The protocol treats this as one grouped retrospective test outside the original decision domain. It is not a permeability dataset.
