# B112 · Does the decoder gain depend on the reference study?

With repeated pools of 32 backbones, the mixture lowered regret on Townsend targets using either study's references. On Kelly targets its advantage depended on which study supplied the measurements. The original decoder improved substantially when switching to Townsend references, while the mixture changed little.

| Target | Within-study Δ | Cross-study Δ | Interaction |
| --- | ---: | ---: | ---: |
| Townsend | −0.01328 [−0.01873, −0.00793] | −0.00861 [−0.01562, −0.00157] | −0.00467 [−0.01177, +0.00248] |
| Kelly | −0.01327 [−0.02209, −0.00358] | +0.01120 [−0.00183, +0.02618] | −0.02447 [−0.04125, −0.00728] |

Δ is mixture minus original regret in log10 PAMPA. Negative values favor the mixture. The interaction subtracts cross-study Δ from within-study Δ. Cross-study Δ was negative for Townsend and positive for Kelly in all 16 draw averages and at all eight budgets. These averages share the same targets.

| Target | Decoder | Within | Cross | Within − cross |
| --- | --- | ---: | ---: | ---: |
| Townsend | Original | 0.15176 | 0.18185 | −0.03009 [−0.04573, −0.01477] |
| Townsend | Mixture | 0.13849 | 0.17324 | −0.03476 [−0.05321, −0.01741] |
| Kelly | Original | 0.22287 | 0.20188 | +0.02100 [+0.00346, +0.03779] |
| Kelly | Mixture | 0.20960 | 0.21308 | −0.00347 [−0.02445, +0.01532] |

## Design

We matched the [within-study protocol means](results/query_heterogeneity/protocols.csv) to 636 Townsend parents in 36 protocols and 458 Kelly parents in 19 protocols. All [28 checks](results/transfer_pools/replay.csv) against B108 passed before cross-study scoring. We then reused the [B109 donor screen](CROSS_STUDY.md) against every target backbone, compound ID and stereospecific graph. Kelly supplied 399 eligible pairs on 177 backbones and Townsend supplied 551 on 295.

For each of 20 five-fold layouts and each fold, we drew 16 pools of 32 donor backbones uniformly without replacement within each pool. All eligible pairs on those backbones entered the original exchange D-opt design. Each direction yielded 1,600 distinct orders of eight pairs on different backbones. Both decoders used the same quantitative contrasts, ridge 0.25 and budgets of 2, 4, …, 16 variants. The mixture assigns equal weight to the original and direction-averaged ring-state kernels.

We averaged regret over layouts, draws and budgets for each parent. The 95% percentile intervals use 5,000 paired resamples of target protocols, retaining parent weights and conditioning on the realized designs. Both studies informed development. The change from B109's single full-pool order to repeated smaller pools changes both availability and order, so it cannot isolate either contribution.

## Reproduction

Run from `B_PAMPA` with an empty output directory.

```sh
python scripts/transfer_pools.py --out runs/b112 --threads 1
```

[Design hashes](results/transfer_pools/designs.json) · [Contrasts](results/transfer_pools/contrasts.csv) · [Budget interactions](results/transfer_pools/budgets.csv) · [Draws](results/transfer_pools/draws.csv) · [Protocols](results/transfer_pools/protocols.csv) · [Checks](results/transfer_pools/status.json)
