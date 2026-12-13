# B105 · How much choice among eligible references is needed?

## Design

The primary question asks whether selecting by exchange D-opt benefits site choice when only **32 reference backbones** are available in each fold. Both arms use the B103 direction-averaged state kernel mixed equally with the original structural kernel, ridge 0.25 and signs of the observed paired differences. The comparison against random selection isolates purchase order and panel composition at this decoder. Comparing against the original raw greedy and exchange controls gauges the complete decision rule.

For each fixed B28 query fold, generate 16 independent permutations of the eligible backbones and retain the first 8, 16, 32 or 64. Keep all eligible binary menus from each retained backbone. Each draw uses 32 independent permutations of all eligible menus as random priorities, filtered to the available pool. Preserve priorities across nested sizes. Both D-opt orders are computed afresh from the original structural kernel. Each schedule buys at most one pair per backbone. Eight purchases of pairs cost 16 variant measurements. With only eight backbones every schedule eventually uses all eight, but the order and selected menu within a backbone can differ.

Score every order separately on the same query parents at all even budgets from 2 through 16. Average regret over the eight budgets, 16 pool draws and 20 layouts within parent, then over parents. At 32 available backbones require a candidate-minus-random difference below −1e−7, a negative upper limit of the paired 95% sublibrary reweighting interval and negative equal-weighted sublibrary and backbone means in each study. All other pool sizes, budgets and comparisons are secondary.

Each redraw summary averages one pool draw per fold across the fixed layouts. Draw ranges reflect availability and finite random streams. Reweighting intervals use the 5,000 B57 cluster draws conditional on the realized pools and decisions. The full pool uses one archived design with the original B103 streams. Its results must replay before interpreting reduced pools.

## Results

**The gain from selecting references grew with the available pool.** At the primary pool size of 32, exchange D-opt lowered integrated regret in every redraw summary for both studies. Only Townsend met the full criterion. The Kelly upper limit was +0.000228, with the same query sublibraries present in each redraw. More draws of available references do not add new query sublibraries.

The table reports exchange D-opt minus random selection at the identical B103 decoder. Negative differences favor exchange. All values are in log₁₀ PAMPA units. Brackets show paired sublibrary reweighting intervals.

| Available backbones | Townsend | Kelly | Redraws favoring exchange, Townsend / Kelly |
|---|---:|---:|---:|
| 8 | −0.00619 [−0.00903, −0.00334] | +0.00360 [−0.00203, +0.00898] | 15 / 2 of 16 |
| 16 | −0.01438 [−0.02025, −0.00829] | +0.00045 [−0.00750, +0.00838] | 16 / 8 of 16 |
| **32** | **−0.02221 [−0.02996, −0.01435]** | **−0.01019 [−0.02104, +0.00023]** | **16 / 16 of 16** |
| 64 | −0.02951 [−0.03867, −0.02029] | −0.02670 [−0.04353, −0.01000] | 16 / 16 of 16 |
| Full | −0.04301 [−0.05491, −0.03176] | −0.04758 [−0.06956, −0.02466] | One fixed pool per fold |

The full pools ranged from 209 to 237 eligible backbones in Townsend and 126 to 153 in Kelly. In Kelly the point estimates showed little value for D-opt ordering with 8 or 16 available backbones. This makes the size of the candidate library important to estimates of measurement efficiency even with the same assay budget.

**Most of the gain appeared early.** With 32 available backbones the differences for Townsend and Kelly were −0.03887 and −0.03135 at two measurements, narrowing to −0.00995 and −0.00087 at sixteen. In Kelly the selected arm's own mean loss increased from 0.20466 at two to 0.21899 at sixteen. The integrated endpoint captures the value of earlier choices when the final measurement budget is uncertain.

At 64 available backbones the B103 candidate also had lower mean regret than original-kernel exchange with raw differences by 0.00752 in Townsend and 0.01491 in Kelly. Both upper sublibrary limits were negative for this secondary comparison. The finite grid does not locate a minimum required pool size.

## Reproduction

Run from B_PAMPA with a fresh output directory.

```sh
python scripts/pool_size.py --out runs/b105 --threads 1
```

The program freezes 442,000 purchase schedules including repetitions. The B103 and raw exchange decoders read the same purchases. Signed recommendations use the undirected mixture only for decoding. Cholesky updates evaluate all eight prefixes, checked against direct solves in each fold. Full-pool replay covers four policies, eight budgets plus their average, three endpoints and both studies.

[Mean regret, hit and large-loss curves](results/pool_size/means.csv) · [Paired comparisons](results/pool_size/contrasts.csv) · [Redraw summaries](results/pool_size/draws.csv) · [Benchmark replay](results/pool_size/replay.csv) · [Seeds and hashes](results/pool_size/plan.json)
