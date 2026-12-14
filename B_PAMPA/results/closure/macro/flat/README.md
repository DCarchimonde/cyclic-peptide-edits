# A control without a fitted ranking

This retrospective comparison uses a uniform initial distribution for every group. With K the existing structural Tanimoto matrix, pair dissimilarity is the square root of 1 − K. The whole-menu rule values a full menu by its average pair dissimilarity. The pair rule values the most dissimilar pair by its dissimilarity times 2 divided by menu size. Both combine menus by the same discrete optimizer. These two controls never need a training label. A third rule reuses the historical integrated panel but applies the update to a flat prior.

At cap 173 the full-menu rule uses all 173 reads and gives mean regret 0.305344 and hit 0.576019. The pair rule spends 172 with regret 0.317408. Reusing the integrated panel with a flat prior gives 0.330903. The historical integrated policy, including its own forecast, gives 0.282430 with hit 0.550209. All three paired loss intervals based on 106 typed scaffold components span zero. These contrasts change the prior, the allocator, or both. They measure the complete decision, whereas the prespecified comparisons hold the prior fixed.

The flat zero-purchase row is compared to the historical integrated plan at cap 173. For comparison between two unmeasured priors use the anchor analysis. The 172 rows match the even-cap comparison.

~~~sh
python scripts/macro_flat.py --inputs runs/check/inv --out runs/flat
~~~
