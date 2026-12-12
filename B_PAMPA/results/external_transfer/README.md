# Kelly calibration for three Ly parent peptides

These two unmodified output tables came from a local CPU run of [B_17](https://github.com/DCarchimonde/cyclic-peptide-edits/commit/8a7e26d44ff63b65f7b7b209a0b301042910fe1f). Run `python run_b.py external-transfer` from B_PAMPA following [the local guide](../../LOCAL_RUN.md). The run reproduced the six B_08 predictions and reported zero linked target parents under the project overlap check.

Each draw uses a shared budget of 16 two-site Kelly panels, equivalent to 32 measured variants. The three related target parents come from one previously examined external study. Only c and d satisfied the single backbone N-methyl edit definition. The published values and spreads come from Tables 3 and 4 of [Ly et al.](https://doi.org/10.1021/acs.jmedchem.3c02162) and are transcribed in [the endpoint file](../../configs/ly2024_transfer_endpoints.csv). Lower published −log₁₀Pe means higher permeability.

| Parent | Better measured point estimate | query_trace choice in all 20 draws | Absolute gap in log₁₀Pe | Published ranges overlap |
| --- | --- | --- | ---: | --- |
| 14a | 14d | 14d | 0.11 | yes |
| 18a | 18c | 18d | 0.51 | no |
| 19a | 19c | 19d | 0.08 | yes |

The target-aware design retained the frozen model's three choices. It selected one of the three measured optima and had a mean regret of 0.19667 log₁₀Pe. The frozen model had the same loss and contrast D-optimal selection had a lower loss of 0.18733. The design did not improve on both primary comparators in this case. The largest miss was 18a. Published range overlap is descriptive and does not provide a significance test.

- [external_transfer.csv](external_transfer.csv) averages over repeated donor draws within each parent and gives the three parents equal weight. Positive query-minus-control regret indicates higher loss for query_trace.
- [external_parents.csv](external_parents.csv) reports each method and parent, including ties and point-estimate gaps. The 20 draws reuse the three targets. They do not increase the independent target sample size.

The optional B_18 margin check reads the original local prediction file. These summary tables alone cannot establish whether the predicted margins moved.
