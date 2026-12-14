# B116. Does sequential reordering add value?

The first six rounds tested 79 purchase rules on the Townsend and Kelly development sets. None met the four original-kernel comparisons. Round g started from the B118 panel. All six rules that reordered this panel retained its four-way result. All four rules that could change its membership missed at least one comparison.

## Procedure

Each fold starts with the same eligible binary menus as B113. The sequential policy receives structural contrasts, a backbone map, candidate orderings and a function that returns one paid difference. Its receipt must match the chosen index at each position. One call buys both variants of the chosen menu and excludes the entire reference backbone from further purchases. Each policy starts with a fresh budget. B113 checks all completed orders and scores the nested cost prefixes using untransformed measured differences.

The seven exploratory rounds were developed in sequence. Each lead is the first configuration of that round. Values below are integrated regret differences relative to exchange D-opt. Each pass count covers greedy and exchange D-opt in each of the two sources.

| Round | Question | Configurations | Lead | Townsend | Kelly | Lead passes | Best passes |
|---|---|---:|---|---:|---:|---:|---:|
| a | Does a Gaussian surrogate reward useful decisions? | 8 | robust_step | −0.00978 | +0.00677 | 1 | 2 |
| b | Can a directional surrogate correct the current forecast? | 12 | repair | −0.00172 | +0.01012 | 0 | 2 |
| c | How should projected response sizes be weighted? | 13 | residual_mean | −0.01353 | +0.01038 | 2 | 2 |
| d | Can the first paid contrast supply a persistent direction? | 14 | anchor_scale | −0.02059 | −0.00508 | 2 | 2 |
| e | How sensitive is this rule to sign and scale uncertainty? | 17 | confidence | −0.00872 | −0.00638 | 1 | 3 |
| f | Does selecting the initial contrast by coherence help? | 15 | coherent | −0.01673 | −0.00575 | 2 | 3 |
| g | Does the same idea preserve the B118 result? | 11 | preserve | −0.01747 | −0.02996 | 4 | 4 |

Round g includes one unchanged B118 replay. The earlier phase d retained machine-scale signs in its exploratory directional projections. Phases e through g count absolute projected values at or below 1e−10 as zero. All phases use the original scoring tolerance for the evaluated choices.

## How the phase g lead works

Start with the first two B118 pairs. At every subsequent step, restrict selection to the unbought members of that panel. Orient the current prediction by the first measured sign and assess three possible sizes of the next contrast. The aim is to retain the query ordering implied by the first contrast under a blend of two structural kernels.

Let $d_i$ be a measured contrast divided by 0.5, $K$ the original contrast kernel and $H$ the undirected state kernel. For a held-out contrast $q$, define $m_q = 0.75 H_{q1} + 0.25 K_{q1}$. Under the original kernel, write $s_q$ and $p_j$ for predictions for the query and a prospective reference, respectively, using only the purchased $d_i$. Let $b_{qj}$ be their conditional covariance divided by the conditional reference variance with ridge 0.25. Evaluate

$$
  F_{qj}(z)= o(s_q-b_{qj}p_j)
             + b_{qj}\,z\,|d_1|\,\mathrm{sign}(H_{j1}),
  \qquad z\in\{0.5,1,2\},
$$

where $o$ is the first paid sign, with +1 used for zero. Buy the candidate maximizing the sum of $m_q\,\mathrm{sign}(F_{qj}(z))$ over the three scales, with equal weights per query parent and equal weights across its unordered contrasts. Replace the prospective value by the purchased difference before the next decision. Rescaling is confined to acquisition.

## Increment over the same B118 panel

| Source | B118 regret | Reordered regret | Paired change | 95% protocol interval |
|---|---:|---:|---:|---:|
| Townsend | 0.12747 | 0.12689 | −0.00058 | [−0.00200, +0.00070] |
| Kelly | 0.17347 | 0.17338 | −0.00009 | [−0.00173, +0.00205] |

All twelve integrated intervals for the six permutations across two sources included zero. Reordering retained the lower regret relative to D-opt. The paired estimates leave its added value over the fixed B118 sequence unresolved.

## Reproduction

Run from B_PAMPA with a fresh output path. The full replay uses one computational thread.

```bash
python scripts/adaptive_design.py --out runs/adaptive_replay
python scripts/adaptive_design.py --phases g --out runs/adaptive_order_only
```

The versioned results are under `results/adaptive_design/`. The plan records the full configuration list and code digests. The schedule file records SHA-256 digests of each 100 × 8 order matrix, encoded as row-major little-endian signed 32-bit integers. For each source, cost 0 denotes the mean over the eight even budgets from 2 to 16. In the comparisons table, `primary` marks a round lead on the original decoder. The protocol table retains that lead's paired differences. The within-panel table contains direct comparisons with B118 for all six restricted permutations. Each source is scored separately. The intervals are descriptive across the reused development data and do not adjust for the search over rules.
