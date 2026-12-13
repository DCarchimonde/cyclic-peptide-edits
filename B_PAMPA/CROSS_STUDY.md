# B109 · Can reference measurements transfer between studies?

The original decoder improved on uniform site choice in both directions. Adding the ring-state channel gave slightly higher mean regret in both directions. Both paired intervals for this increment include zero. The within-study gain from the added channel did not recur here.

| Reference study → target | Target parents | Uniform | Original | Ring mixture | Mixture − original [95%] |
| --- | ---: | ---: | ---: | ---: | ---: |
| Kelly → Townsend | 636 | 0.20244 | 0.16238 | 0.16329 | +0.00091 [−0.01325, +0.01535] |
| Townsend → Kelly | 458 | 0.24008 | 0.19858 | 0.20595 | +0.00737 [−0.00942, +0.02792] |

Regret is the shortfall in measured log10 PAMPA from the best available site. Original minus uniform was −0.04006 [−0.05764, −0.02342] for Townsend and −0.04150 [−0.07042, −0.01354] for Kelly. With only the signs of the same contrasts, the secondary mixture minus original differences were +0.01592 and +0.03256.

## Design

Each direction uses one donor purchase order shared by the entire target study. We screened all suitable binary donor menus against all target parents and options for a shared stripped backbone, compound identifier or stereospecific graph. None overlapped. The Kelly donor pool contained 399 menus on 177 backbones. Townsend supplied 551 menus on 295 backbones. The target sets contained 1,357 Townsend and 979 Kelly options.

The original kernel selects eight reference pairs on distinct backbones by greedy D-opt followed by one forward exchange pass. We fixed both orders before scoring. At each prefix, both B108 decoders receive identical quantitative differences between donor variants and use zero-prior kernel ridge regression with ridge 0.25. The mixture weights the original and [direction-averaged state kernels](RING_CONTEXT.md) equally. On the target side, the decoders receive structures alone. Target measurements score the frozen choices. Every prefix prediction was checked against a separate solve using only its paid references.

Average regret equally across the eight even budgets from 2 through 16 variants, then equally across target parents. Tied scores share selection weight. Paired 95% intervals use 5,000 reweightings of the 36 Townsend or 19 Kelly target sublibraries at fixed donor order. Both studies contributed to development. These two transfers measure sensitivity to the reference source.

## Reproduction

From `B_PAMPA`, choose a new destination.

```sh
python scripts/cross_study.py --out runs/b109 --threads 1
```

[Pool counts and hashes](results/cross_study/designs.json) · [All budgets](results/cross_study/means.csv) · [Paired intervals](results/cross_study/intervals.csv) · [Checks](results/cross_study/status.json)

Each order hash covers the compact JSON list of the 16 parent–variant record IDs in purchase order. The uniform reference uses no measurements and is repeated across budget rows for pairing.
