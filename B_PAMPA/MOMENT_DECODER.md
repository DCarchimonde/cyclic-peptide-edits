# B101 · Can a model trained in the other study decode a paid pair?

The learned sign decoder missed all four primary comparisons. Townsend's loss increased by about 0.04 log units on either measurement schedule. Kelly's result changed direction across schedules. Holding the purchases fixed locates a limitation in the transfer of signed effects, even without using the learned model to select references.

## Fixed purchases, different predictions

The [B55 orders](CHOICE_DESIGN.md) determine every purchase. Each prefix contains one to eight distinct binary reference pairs on different backbones, costing two to sixteen measured variants per fold. The same schedules, folds and kernel as B89 carry through. No decoder gets a query label. The [B87 regressor](TRANSPORT_DESIGN.md) trained on Kelly to decode Townsend, and conversely. It supplies one estimate $H_{ij}=E[D_i\,\mathrm{sign}(Y_j)/2]$ per query option difference $D_i$ and reference contrast $Y_j$, conditional on structure.

For a given prefix let $R$ be the reference contrast kernel plus $0.25 I$, $C$ the cross-kernel of query and reference contrasts, and $S$ the diagonal matrix of square roots of the diagonal entries of $R$. Let $s=\mathrm{sign}(y)$, with zero for a tie. Use the centered Gaussian working model for the reference sign covariance, with elementwise arcsine

$$
A=\frac{2}{\pi}\arcsin(S^{-1}RS^{-1}).
$$

The primary decoder uses the linear projection $2HA^{-1}s$. This follows by setting the observation second moment to $A$ and the query-by-observation moment to $2H$. A centered Gaussian reference vector yields the arcsine formula because the disagreement probability for two standardized projections of an isotropic normal is the angle between them divided by $\pi$. Observed ties contribute a zero entry to $s$. They remain in the solve.

For a query with $m$ options, collect one edge prediction for each unordered pair. Use a row of $B$ with +1 at the first option and −1 at the second. The zero-mean scores minimizing squared disagreement with edge predictions $d$ are $B^\top d/m$ because $B^\top B=mI-\mathbf{1}\mathbf{1}^\top$. Recommend the highest score and average the outcome of tied recommendations. All options participate.

## Readout

The table gives mean regret in log10 PAMPA units. Each parent receives equal weight after averaging all eight budgets and 20 layouts. Lower is better. All methods received exactly the same observations within each column.

| Decoder | Edge prediction | Townsend greedy | Townsend exchange | Kelly greedy | Kelly exchange |
| --- | --- | ---: | ---: | ---: | ---: |
| Learned signs, primary | $2HA^{-1}s$ | 0.18225 | 0.18872 | 0.20513 | 0.20630 |
| Original KRR | $CR^{-1}y$ | 0.14115 | 0.14437 | 0.20956 | 0.20334 |
| Sign KRR | $CR^{-1}s$ | 0.13888 | 0.13910 | 0.20190 | 0.19427 |
| Gaussian signs | $\sqrt{2/\pi}\,CS^{-1}A^{-1}s$ | 0.13846 | 0.13941 | 0.20115 | 0.19412 |
| B87 randomized signs | $2H_{\mathrm{null}}A^{-1}s$ | 0.16524 | 0.17377 | 0.20894 | 0.21065 |
| Independent votes | $2Hs$ | 0.18099 | 0.18768 | 0.20680 | 0.20800 |
| Learned quantitative | $\sqrt{2\pi}\,HSR^{-1}y$ | 0.18529 | 0.18743 | 0.20172 | 0.19963 |

The Gaussian sign and learned quantitative formulas use the identity $E[D\,\mathrm{sign}(Y)/2]=\mathrm{Cov}(D,Y)/(\sqrt{2\pi}\,\mathrm{sd}(Y))$ for centered jointly Gaussian variables. It follows by conditioning on $Y$. The randomized model used one common sign flip per donor backbone before fitting.

| Study and schedule | Primary minus original KRR | 95% protocol reweighting interval |
| --- | ---: | ---: |
| Townsend greedy | +0.04110 | [+0.02557, +0.05797] |
| Townsend exchange | +0.04436 | [+0.02593, +0.06260] |
| Kelly greedy | −0.00443 | [−0.02496, +0.01850] |
| Kelly exchange | +0.00296 | [−0.01096, +0.02174] |

The primary criterion requires negative differences below −0.0000001, negative upper interval limits and negative differences after giving equal weight to protocols and to backbones, in all four rows. Kelly greedy reverses under equal protocol weighting (+0.01422). The 5,000 paired reweightings hold fitted models, folds and purchases fixed. Both studies informed development.

On Townsend, replacing $H$ with the Gaussian kernel moment while keeping the same sign observations and covariance correction lowered regret by 0.04379 and 0.04932. Dropping the covariance correction alone changed regret by less than 0.0013. Reintroducing measured magnitudes with the learned moment still left a gap above 0.043 versus original KRR. The next decoder to prioritize uses structural similarity directly.

## Reproduce

Run from the B_PAMPA directory in the Python 3.12 CPU environment. Choose a fresh output path. The first command rebuilds B55 and B87 from the four frozen tables in a temporary directory.

```bash
python scripts/moment_decoder.py --out runs/b101 --threads 1
```

If B55 and B87 already exist, supply their directories. The order argument also accepts the B55 JSON file.

```bash
python scripts/moment_decoder.py --orders runs/b55 --moments runs/b87 --out runs/b101_cached --threads 1
```

The runner verifies the B55 digest with either line ending, the B87 training manifest and array hashes, pair identifiers, study directions, query membership and purchase costs. Six algebra checks cover least squares, both orientation reversals, zero contrasts and recovery of the two kernel formulas. The largest difference between centered direct KRR and projected edge scores was $3.34\times10^{-16}$ or smaller. All 96 original B89 quantities replayed within tolerance.

[Plan](results/moment_decoder/decoder_plan.json) · [Fit and schedule checks](results/moment_decoder/decoder_inputs.json) · [Means](results/moment_decoder/decoder_means.csv) · [Paired contrasts](results/moment_decoder/decoder_intervals.csv) · [Replay](results/moment_decoder/decoder_replay.csv) · [Status and hashes](results/moment_decoder/decoder_status.json)

## B101b · Does the same pattern appear under random purchases?

This follow-up was added after the primary readout. It replaces the two D-opt schedules with the 32 archived random streams per fold. Each stream makes its own recommendations before the losses are averaged.

| Study | Learned signs | Original KRR | Difference | 95% protocol reweighting interval |
| --- | ---: | ---: | ---: | ---: |
| Townsend | 0.18718 | 0.17101 | +0.01617 | [+0.01069, +0.02178] |
| Kelly | 0.23360 | 0.22680 | +0.00680 | [+0.00163, +0.01154] |

The learned decoder also lost ground on both studies under random purchases. Its differences against the B87 randomized-sign model were +0.00088 and −0.00024. Both protocol intervals contain zero. The 96 numerical replay checks use the archived quantitative and sign-only KRR values in [B98](results/value_factorial/means.csv).

```bash
python scripts/moment_decoder_random.py --orders runs/b55 --moments runs/b87 --out runs/b101b --threads 1
```

Omit both cache arguments for a fresh fit. [Post-readout contrasts](results/moment_decoder_random/random_contrasts.csv) · [Verification](results/moment_decoder_random/random_status.json)
