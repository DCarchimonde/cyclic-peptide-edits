# One random reference can suffice for several decisions

The six-page proof is in `manuscript/shared_minimax.tex`. Theorem 1 gives finite sufficient conditions for a single randomized reference to attain the worst-case expected regret of the unrestricted observer. The unknown state is chosen before the draw. The decision rule needs the norm bound in advance. It may randomize final choices. A measurement is a signed difference for one binary reference, at cost two. Theorem 2 shows that the benefit of additional observations can be strict for orthogonal menus. Proposition 3 derives a converging finite approximation for more general banks with independent error directions. Its conic program is a mathematical construction. No grid optimization was used for the reported data.

## Structural evidence

All twelve geometries pass the finite certificate at the archived ridge of 0.25. The largest lower–upper discrepancy is 3.78e-15. Independent SVD verification of serialized policies gives 6.00e-15. Calculations use double precision. The eight held-team folds, recovered query, and three calendar pools overlap and must not be interpreted as twelve independent replications.

Across eight teams the mean relative reduction in worst-case risk from the optimal fixed singleton lower bound is 0.725%. Against the optimal fixed eight-pair lower bound the corresponding mean is 0.100%. All 64 numerical differences are positive. The smallest is 1.75e-7 in absolute units. The comparator here is an optimized fixed reference panel with randomized recommendations. These are conditional guarantees in the model.

## Historical outcomes

Minimum compatible norm across the eight held teams ranges from 1.681 to 2.544. At a unit bound all eight lie outside the model, and one exceeds the corresponding regret bound. At bound 4 all eight lie inside. The randomized policy's mean observed regret at bound 4 is 0.122928. Uniform guessing gives 0.122978 and both original D-optimal designs give 0.095972 with their original decoder at the same one-pair cost. None of the eight tested radii beats either D-optimal design empirically. The archived replay is retrospective.

## Reproduction

Run from the B_PAMPA directory after placing the scripts, results and manuscript in the corresponding directories. Verification needs Python 3.10+ and NumPy alone. It uses the archived geometry, realized policy coefficients and lower-bound weights.

```sh
OPENBLAS_NUM_THREADS=1 python scripts/verify_shared_minimax.py --out results/shared_minimax
```

To rebuild from the original caches use the project's RDKit and scientific Python environment and its original multicentre certificates and reviewed panels. The first command fits the structural rules. The second scores stored policies without refitting. Recheck generated files using the third command.

```sh
python scripts/shared_minimax.py --out results/shared_minimax
python scripts/shared_minimax_replay.py --out results/shared_minimax
OPENBLAS_NUM_THREADS=1 python scripts/verify_shared_minimax.py --out results/shared_minimax > results/shared_minimax/verification.json
```

From the manuscript directory, run `pdflatex shared_minimax.tex` twice for the supplement. Reproduction of its numerical results uses the CSV files.

## File guide

| File under results/shared_minimax | Contents |
| --- | --- |
| geometry.json | Numeric Gram matrix and per-case zero-based row indices, menu sizes and weights. No raw structures or outcomes. |
| bounds.csv | Radius, lower and upper bounds, branch feasibility, operator constants and explicit checks. Margin denotes the minimum eigenvalue of the quadratic certificate or the clipping threshold minus KD. |
| rules.csv | One row per target option and reference pair. Draw one common pair with probability draw. Compute the multiplier below and add slope times that multiplier to center. Divide the resulting weighted probabilities by the menu weight. |
| witnesses.csv | Joint vertex indices and lower-bound mixture weights. |
| deterministic.csv | Archived fixed-panel lower and upper bounds and conservative relative gain. |
| synthetic.csv | Binary cases with three independent observations, including one requiring clipping for this construction. |
| orthogonal.csv | Equal and unequal costs for the independent-coordinate model. |
| checks.json, verification.json | Fit and independent verification summaries. |
| replay.csv | Outcome diagnostics by split and assumed bound, including weighted hit rates and expected regret. |
| replay_held.csv | Equal-team summaries. Outside-model and over-bound columns count affected teams. |

For a raw reference difference z and known radius B, the update multiplier is clip(z / (B times scale), -cap, cap). Clipping occurs after scaling. Each rule is constructed jointly for the entire split, with one shared reference draw.
