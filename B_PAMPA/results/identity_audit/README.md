# Entity audit and matched purchase design

These summary tables were returned from the [B_25–27 analysis](https://github.com/DCarchimonde/cyclic-peptide-edits/commit/d0df31387f0a5a0f2429a64793ff3ca615555e3b). The seven comparator policies and primary comparison are specified in that version. Code and data for the two PAMPA studies can be used offline with `python run_b.py audit-batch --threads 2 --offline`.

## B_25

All 42 original summary values were reproduced. Of 1,000 study × layout × block × policy purchase lists, 211 contained repeated variant graphs. In the original gap-weighted coverage policy, 16 purchased option records per block corresponded to 15.76 distinct graphs on average for Townsend and 15.68 for Kelly. The 4,974 graph-overlap occurrences span repeated layouts and five strategies. They do not count unique parents or determine how a prediction was formed.

The following differences exclude queries purchased by either policy and queries for which either policy bought at least one of the variant IDs or canonical graphs. The exclusion changes the evaluation population. These are the no_purchased_variant rows in entity_effects.csv.

| Comparison of average regret | Townsend | Kelly |
|---|---:|---:|
| B_22 reuse versus direct answers only | −0.020183 | −0.031324 |
| B_23 coverage versus matched margin with reuse for both | −0.018723 | −0.017892 |
| B_24 cross-sublibrary reuse versus direct answers only | −0.011281 | −0.022557 |

## B_26

Each of the 200 blocks could support eight complete binary menus with distinct backbones and 16 distinct variant IDs and isomeric graphs per policy. No query was removed from the primary comparison. Lower average regret favors the coverage policy when the gap is negative. Hit-rate differences below are in percentage points.

| Study | Gap-weighted coverage | Query trace | Δ regret | Δ hit | Layouts with lower regret |
|---|---:|---:|---:|---:|---:|
| Townsend | 0.122477 | 0.125991 | −0.003514 | +0.802 | 14/20 |
| Kelly | 0.189498 | 0.195604 | −0.006106 | +0.415 | 11/20 |

Both mean differences were negative on the common unpurchased subset with no variant overlap (−0.003157 and −0.003895). On that subset Kelly's hit-rate difference was −0.161 percentage points. Uniform coverage (0.184564) and nearest-query coverage (0.185558) achieved lower overall Kelly regret than the gap-weighted policy. Method ranking varies with study and endpoint.

Decisions share the same underlying observations across layouts. Each layout creates five budget blocks per study. These contrasts do not establish independent replication or a universal best policy. Purchased parents contribute exact answers to the main B_26 estimand. B_28 will separately evaluate only disjoint query folds, with structures visible for acquisition design.

## Files

The SHA-256 values in batch_status.json record the original Windows files. B_27 was an optional source inventory. Neither attachment was obtained and no external validation panel was verified. Its network log and empty indexes are omitted. The manifest retains their checksums. No attachment contents, model weights or parent-level prediction files are included here.
