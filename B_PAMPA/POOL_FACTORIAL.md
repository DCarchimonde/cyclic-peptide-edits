# B108 · Does ring context help when few references are available?

## Protocol

Use the **same measured differences** in a two-by-two comparison. The two purchase rules are exchange D-opt selected with the original kernel, and a random menu order averaged after scoring over the 32 B105 streams. The two decoders are the original kernel and the equal-weight B103 mixture of that kernel with direction-averaged ring states. All decoders use the quantitative difference between paid variants and ridge 0.25.

The focal contrast compares mixture minus original regret on the same exchange purchases with **32 available backbones**. Average over eight even budgets from 2 through 16 paid variants, 16 pool draws and 20 layouts within parent, then over parents. A gain requires a difference below −1e−7, an upper 95% sublibrary reweighting limit below zero, and negative differences under equal sublibrary and equal backbone weighting in both studies. The 5,000 B57 cluster draws reweight the same parents across all four arms.

Secondary contrasts estimate the decoder effect for random purchases and the exchange-minus-random effect for each decoder. The interaction subtracts the decoder effect for random purchases from that for exchange purchases. A negative interaction means a larger reduction in loss under exchange. Other B105 pool sizes are secondary. Require the same availability and order hashes as B105, replay its original exchange curves and replay both intact exchange means from B107.

At 32 available backbones, also compare draws with none versus at least one of the eight high-use B100 backbones available. Repeat the grouping by their presence among the eight exchange purchases. Within each fold with both conditions represented, average over qualifying draws separately and weight each fold by its query count in both groups. This descriptive comparison keeps query composition matched across conditions. It uses only reference availability and selections to define the groups.

## Results

**Adding the ring-state channel lowered regret on the same exchange purchases in both studies.** At 32 available backbones the mixture lowered regret in all 16 redraw summaries in each study. The hit rate rose by 2.61 percentage points in Townsend and 1.36 in Kelly. The rates of losses at least as large as log₁₀(2) fell by 1.95 and 2.05 percentage points, respectively.

| Study | Selection | Original regret | Mixture regret | Difference with 95% sublibrary interval |
|---|---|---:|---:|---:|
| Townsend | Exchange | 0.15176 | 0.13849 | −0.01328 [−0.01873, −0.00793] |
| Townsend | Random | 0.17170 | 0.16039 | −0.01131 [−0.01587, −0.00692] |
| Kelly | Exchange | 0.22287 | 0.20960 | −0.01327 [−0.02209, −0.00358] |
| Kelly | Random | 0.22760 | 0.22381 | −0.00379 [−0.00782, +0.00118] |

The interaction in Townsend was −0.00197 [−0.00415, +0.00028]. Its estimates favor ring context in both purchase rules. In Kelly the interaction was −0.00948 [−0.01637, −0.00278]. Exchange selection yielded a larger gain from ring context there.

### Do high-use references account for the gain?

At 32 available backbones, 100 Townsend and 96 Kelly folds had draws with and without any of the eight high-use backbones. The mean decoder effect for exchange in Townsend was −0.01185 without these references and −0.01414 with at least one available. In Kelly it was −0.00491 without and −0.01622 with. Having access to these references coincided with a larger gain in Kelly. Other available backbones varied between draws as well.

The B103 mixture had lower mean regret on exchange purchases at every pool size examined. On the full Kelly pool, the paired sublibrary interval for this decoder comparison included zero [−0.03889, +0.00522]. This development analysis builds on B107 and reuses the two studies and the B105 draws.

## Reproduction

From B_PAMPA, run the following command with a fresh output directory.

```sh
python scripts/pool_factorial.py --out runs/b108 --threads 1
```

The code rebuilds the B105 nested pool draws and purchase schedules, checks all four hashes, then scores both decoders. It replays the raw exchange curves from B105, all four intact-pool means from B103 and both intact exchange means from B107. Each replay uses regret, hit rate and the indicator for at least log₁₀(2) units of loss.

[Mean outcomes by cost](results/pool_factorial/means.csv) · [Paired effects and interactions](results/pool_factorial/contrasts.csv) · [Draws](results/pool_factorial/draws.csv) · [Exposure to high-use backbones](results/pool_factorial/exposure.csv) · [Replay](results/pool_factorial/replay.csv) · [Checks](results/pool_factorial/status.json)
