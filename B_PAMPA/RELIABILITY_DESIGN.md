# B114 · Selecting reference pairs by alignment of two structural representations

The final development selector, [B114e](#b114e--target-geometry-alone), uses the current collection’s structures alone. At the original quantitative readout it reduced mean regret against both D-opt comparators in each of the two studies. The preceding stages record how the method arose and where the historical-label approaches failed. All five stages reuse the same development studies.

## Question

A useful calibration pair must distinguish two sites and transfer a directional preference to other molecules. Does selecting for both properties improve decisions under the unchanged original quantitative decoder?

## Design fixed before B114 readout

For a prospective reference, compute how the structural kernel orders the **opposite study's** variant pairs if the prospective left option were to win. Each historical parent carries equal weight, divided uniformly between its option pairs. Multiplying those order signs by the measured left-minus-right differences of historical pairs yields an orientation-specific utility. Divide by the weighted absolute difference to express it as a fraction of the oracle gain. Repeat with the direction-averaged ring mixture. Drop one historical sublibrary at a time. Use the largest worst-case gain attainable by picking a single orientation across both kernels and all omissions. Truncate at zero. This fraction, called r, lies between zero and one. Reversing the prospective pair exchanges the possible orientations and leaves r invariant.

Multiply the original ridge-regularized contrast covariance on both sides by diag(sqrt(1+r)). This adds log(1+r) per chosen reference to the original log volume. Select greedily and apply one forward coordinate-exchange pass as in the historical D-opt policy. This is the primary method. Rerank the full eligible pool on every fold. Hold all 20 layouts, eight prefix budgets, query parents and readout costs fixed. Primary evaluation uses the original quantitative decoder. The mixed decoder is a separate sensitivity analysis.

Controls vary a single ingredient of this approach. Use the greedy pass alone, use the original kernel alone for historical voting, reduce the weight of r by a factor of four, replace 1+r by its square, flip historical difference signs by backbone, or rank only by the historical fraction. Keep every result. No target measurement, chemical-series score or result of earlier purchases informs a reference order.

These two studies informed earlier work. This experiment tests whether an opposite-study rule carries further on the same development populations.

### B114a result

All disjoint donor parents were eligible, giving 458 parents and 588 contrasts for Townsend, and 636 parents and 806 contrasts for Kelly. The best robust fractions were 0.231 and 0.366, respectively. The rule gave a positive score to 278 of 551 binary Townsend menus and 213 of 399 Kelly menus.

The table gives mean regret change against greedy / exchange D-opt, averaged over the eight costs. Negative favors the proposed order.

| Selector | Original Townsend | Original Kelly | Mixed Townsend | Mixed Kelly |
| --- | ---: | ---: | ---: | ---: |
| Historical reliability | +0.04836 / +0.04514 | −0.00448 / +0.00173 | +0.07936 / +0.07631 | −0.01430 / −0.00967 |
| Greedy alone | +0.05635 / +0.05313 | +0.00217 / +0.00838 | +0.08899 / +0.08595 | −0.01208 / −0.00745 |
| Original voting kernel | +0.01273 / +0.00951 | +0.01876 / +0.02498 | +0.03198 / +0.02893 | +0.00204 / +0.00668 |
| Quarter bonus | +0.00433 / +0.00111 | −0.00597 / +0.00025 | +0.01165 / +0.00860 | −0.00877 / −0.00414 |
| Double log bonus | +0.05282 / +0.04960 | −0.01017 / −0.00395 | +0.08772 / +0.08467 | −0.01112 / −0.00648 |
| Flipped signs | +0.00898 / +0.00576 | −0.01104 / −0.00482 | +0.00708 / +0.00403 | −0.01928 / −0.01465 |
| Reliability alone | +0.03137 / +0.02815 | +0.01691 / +0.02313 | +0.05303 / +0.04998 | +0.04754 / +0.05218 |

The original decoder gave 0 of 4 passes for each selector. The historical orientation that would help the donor can fail in the recipient. In Townsend the primary rule raised regret from 0.14115 under greedy D-opt to 0.18951. Its paired 95% protocol reweighting interval for the increase was [0.02964, 0.06903]. See [every comparison](results/reliability_design/comparisons.csv) and [individual budgets](results/reliability_design/means.csv).

An initial run stopped while checking a missing mixed-greedy budget curve in the shared benchmark. After the replay check was restricted to the 168 archived entries, the schedules matched the first run byte for byte. The initial plan, schedule hashes and selector snapshot are in `runs/reliability_incomplete`.

## B114b · Transfer of unsigned gap size

Protocol added after seeing B114a. The historical direction may be unreliable even when the typical size of a contrast transfers. Fit a local mean of the absolute gap using only the opposite study. Each donor parent contributes one unit of mass divided across its unordered contrasts. Multiply those weights by the squared cosine between the historical and candidate contrast vectors, setting zero norms to zero. Use the mixed representation for this cosine. Add one unit of mass at the historical mean absolute gap before normalizing. Divide the estimated gap by the same historical mean to obtain a relative scale s. This estimator is invariant to any swap of two options and to a global rescaling of the historical endpoint.

The primary score is the original regularized log determinant plus twice the sum of log s. This is the log volume after scaling the contrast coordinates by their predicted relative magnitude. Use the same greedy construction and forward exchange. Compare the original kernel and the ring-state kernel alone for the neighbor weights, halve the log bonus, remove the exchange step, shuffle donor magnitudes, or rank only by s. Retain the original benchmark and all acquisition, scoring and evaluation rules. This follow-up is exploratory.

### B114b result

The estimated relative gap ranged from 0.923 to 1.177 in Townsend and 0.832 to 1.182 in Kelly. Each selector passed 0 of 4 comparisons under each decoder. The primary 95% protocol reweighting intervals against greedy D-opt were [−0.00521, 0.02353] in Townsend and [−0.02259, 0.02041] in Kelly.

| Selector | Original Townsend | Original Kelly | Mixed Townsend | Mixed Kelly |
| --- | ---: | ---: | ---: | ---: |
| Local magnitude | +0.00867 / +0.00545 | −0.00180 / +0.00441 | +0.03608 / +0.03303 | −0.01163 / −0.00700 |
| Greedy alone | +0.00963 / +0.00641 | −0.00174 / +0.00447 | +0.03717 / +0.03413 | −0.01143 / −0.00679 |
| Original neighbors | +0.04370 / +0.04048 | +0.02438 / +0.03060 | +0.03261 / +0.02956 | +0.03543 / +0.04007 |
| Ring-state neighbors | +0.06176 / +0.05854 | +0.02234 / +0.02855 | +0.07457 / +0.07153 | +0.04247 / +0.04711 |
| Single log bonus | +0.00587 / +0.00265 | +0.00127 / +0.00749 | +0.02849 / +0.02544 | −0.00729 / −0.00266 |
| Shuffled gaps | +0.03841 / +0.03518 | +0.01647 / +0.02268 | +0.03360 / +0.03055 | +0.03998 / +0.04462 |
| Magnitude alone | +0.04844 / +0.04522 | −0.00377 / +0.00244 | +0.05992 / +0.05688 | −0.00262 / +0.00202 |

See [all comparisons](results/reliability_design/magnitude/comparisons.csv) and [the curves](results/reliability_design/magnitude/means.csv).

## B114c · Second moments of historical predictions

Protocol added after B114b. An average gap or an average direction discards variation among protocols. Use each disjoint historical protocol to fit a separate kernel ridge regression on within-parent differences. Divide each parent's total sample weight uniformly over its contrasts. Rescale the historical gaps to unit root mean square over equally weighted parents. Transfer the historical predictors to unmeasured target contrasts. Give each protocol equal probability. The resulting second moment B of predicted contrasts is positive semidefinite even if historical protocols predict different winners.

Test a new log determinant by augmenting the original contrast covariance R with B. Keep the original readout. Give the second moment the units of the original contrast kernel by multiplying by the mean donor contrast variance before adding it. Test both the uncentered second moment and the covariance centered across protocols. The primary order uses predictions from the mixed kernel and the uncentered moment. Check the same method on the original and ring-state representations, and compare with a shuffled-sign null. Retain greedy and exchange results for each. Each protocol can have its signs reversed independently without changing the uncentered primary order, as can either option of any candidate.

### B114c result

The main adjustment to the regularized covariance diagonal averaged 0.175 in Townsend and 0.111 in Kelly. The primary 95% paired intervals against greedy D-opt spanned zero in both studies. Centering the predictions passed the exchange comparison in Townsend only, under greedy and exchange selection. The other original and mixed comparisons failed.

| Selector | Original Townsend | Original Kelly | Mixed Townsend | Mixed Kelly |
| --- | ---: | ---: | ---: | ---: |
| Second moment, exchange | −0.00327 / −0.00650 | +0.00150 / +0.00771 | +0.01219 / +0.00914 | −0.00690 / −0.00226 |
| Second moment, greedy | −0.00359 / −0.00681 | +0.00103 / +0.00724 | +0.01167 / +0.00862 | −0.00598 / −0.00135 |
| Centered, exchange | −0.00453 / −0.00775 | +0.00072 / +0.00694 | +0.00372 / +0.00067 | −0.00375 / +0.00089 |
| Centered, greedy | −0.00383 / −0.00705 | +0.00154 / +0.00776 | +0.00361 / +0.00056 | −0.00178 / +0.00286 |
| Original, exchange | +0.00609 / +0.00287 | +0.00155 / +0.00777 | +0.01830 / +0.01525 | +0.00789 / +0.01252 |
| Original, greedy | +0.00248 / −0.00074 | +0.00541 / +0.01163 | +0.01801 / +0.01496 | +0.01727 / +0.02191 |
| Ring state, exchange | −0.00257 / −0.00580 | +0.00877 / +0.01499 | +0.01325 / +0.01020 | +0.00211 / +0.00675 |
| Ring state, greedy | −0.00250 / −0.00573 | +0.00599 / +0.01221 | +0.01706 / +0.01401 | +0.00321 / +0.00785 |
| Flipped, exchange | −0.00183 / −0.00505 | −0.00058 / +0.00563 | +0.00868 / +0.00563 | −0.00105 / +0.00359 |
| Flipped, greedy | −0.00282 / −0.00604 | −0.00087 / +0.00534 | +0.00646 / +0.00341 | −0.00055 / +0.00409 |

See [all comparisons](results/reliability_design/second/comparisons.csv) and [the curves](results/reliability_design/second/means.csv).

## B114d · Weighting the NH contrast using evidence from two spaces

This experiment follows the observed complementarity of B115 and B117 on these development studies. B115 positive spectral exchange passed both Townsend comparisons, and B117 matched NH contrast passed both Kelly comparisons. A diagnostic of the available structural inputs showed that alignment of the NH and ring-state contrast kernels differed between the studies. We use this difference as a possible explanation, then test a continuous selector. Both the hypothesis and this benchmark are exploratory.

Let X denote the within-parent differences of the three counts of NH groups at the three symmetric distances about a site. Define H = XXᵀ. Let S be the contrast kernel for all direction-averaged ring states. For the measurement-free target collection, compute t as the squared cosine of H and S in the Frobenius inner product. For the disjoint historical study, project the historical gap vector onto the column space of S. Let d be the squared fraction of this projected vector retained by orthogonal projection onto the columns of X. Both calculations use uniform parent weight split over contrasts. Numerical rank uses 1e−8 times the largest eigenvalue.

Use the nonnegative part of √(td) − √((1−t)(1−d)) as a coefficient a. This is the positive part of the cosine of the sum of two angles of misalignment. Evidence in both spaces must together exceed the residual for the NH bonus to enter. This coefficient is a heuristic for combining two geometric diagnostics.

For each selected prefix combine the B115 positive spectral objective with coefficient 1−a and the B117 sum of squared NH contrast per regularized original contrast variance with coefficient a. Test both greedy and one forward exchange, with exchange primary. Test using each fraction by itself, the untruncated geometric mean, the clipped linear excess max(0,t+d−1) and an historical backbone sign shuffle. Retain both endpoint selectors. Fit once per historical study. Score all target menus structurally with no study identifier or target measurement. Use the original B114 rule throughout.

### B114d result

The target alignment t was 0.212 in Townsend and 0.544 in Kelly. The historical retention d was 0.447 and 0.806 respectively. This gave coefficients of 0 and 0.365. The selector passed all four development comparisons under the original readout. Greedy selection alone also passed four. The alternative readout passed two comparisons for the primary selector. See [all comparisons](results/reliability_design/angular/comparisons.csv), [all budgets](results/reliability_design/angular/means.csv) and [protocol effects](results/reliability_design/angular/protocols.csv).

| Selector | Original Townsend | Original Kelly | Mixed Townsend | Mixed Kelly |
| --- | ---: | ---: | ---: | ---: |
| Angular exchange | −0.01266 / −0.01588 | −0.03224 / −0.02603 | −0.00806 / −0.01111 | −0.00793 / −0.00330 |
| Angular greedy | −0.00900 / −0.01222 | −0.03328 / −0.02706 | −0.00478 / −0.00783 | −0.00690 / −0.00227 |
| Linear excess | −0.01266 / −0.01588 | −0.02151 / −0.01530 | −0.00806 / −0.01111 | −0.00157 / +0.00307 |
| Flipped | −0.01266 / −0.01588 | −0.00454 / +0.00168 | −0.00806 / −0.01111 | −0.00497 / −0.00034 |
| Geometric mean | +0.05060 / +0.04737 | −0.02451 / −0.01830 | +0.05760 / +0.05455 | +0.00108 / +0.00572 |
| Historical retention | +0.03551 / +0.03229 | −0.03857 / −0.03236 | +0.04085 / +0.03780 | −0.00025 / +0.00439 |
| NH only | +0.06137 / +0.05814 | −0.03609 / −0.02987 | +0.04938 / +0.04633 | +0.00389 / +0.00853 |
| Spectral only | −0.01266 / −0.01588 | −0.00454 / +0.00168 | −0.00806 / −0.01111 | −0.00497 / −0.00034 |
| Target alignment | +0.04440 / +0.04118 | −0.02324 / −0.01703 | +0.05679 / +0.05374 | +0.00025 / +0.00488 |

At the primary readout, mean regret was 0.12848 versus 0.14115 / 0.14437 in Townsend and 0.17732 versus 0.20956 / 0.20334 in Kelly. Differences favored the selector at each of the eight costs. The 95% protocol reweighting intervals were [−0.02009, −0.00577] / [−0.02494, −0.00687] in Townsend and [−0.06029, −0.00642] / [−0.04959, −0.00169] in Kelly.

## B114e · Target geometry alone

The preceding selector requires another study's labels. A diagnostic using only unlabeled structural matrices found that leading-mode retention is close to the historical retention for Kelly. Test the leading mode with no donor and exclude repeat visits at the farthest shell on six-unit rings. Define d as the fraction of the leading eigenvector's squared length retained in the NH column space, averaged over all tied leading eigenvectors. Keep t and the angular rule from B114d. Use no target scores. Evaluate exchange and greedy. Check three alternative retention measures based on the ring-state feature variance, ring-state Gram matrix and projection on both sides of the Gram matrix.

For sensitivity, give eligible candidates one of 32 seeded random priority orders in each fold. Break ties on incremental score within 1e−10, using a single priority order for all steps in the fold. Keep an incumbent when a proposed exchange improves the objective by at most 1e−10. Also report the number of ties at each stage. This checks the effect of candidate order conditional on the frozen controls.

### B114e result

Both greedy and exchange passed all four original-decoder comparisons. The two-sided and one-sided Gram projections and the feature variance criterion each passed two. The leading eigenvalue was simple in each study. Townsend gave t = 0.21332, d = 0.10561 and a = 0. Kelly gave t = 0.54444, d = 0.82083 and a = 0.38281. The rule therefore retained spectral exchange in Townsend and gave partial weight to the NH term in Kelly. The observed benefit depends on which measure of structural variation is retained. For example, in Kelly, one-sided Gram retention gave a = 0.12647 and lost the advantage over exchange D-opt.

| Study | Comparator | Mean regret change | 95% protocol reweighting interval | Equally weighted protocols | Equally weighted backbones | Protocols improved |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Townsend | Greedy D-opt | −0.01266 | [−0.02009, −0.00577] | −0.01384 | −0.01111 | 26/36 |
| Townsend | Exchange D-opt | −0.01588 | [−0.02494, −0.00687] | −0.01791 | −0.01517 | 24/36 |
| Kelly | Greedy D-opt | −0.03847 | [−0.06757, −0.01237] | −0.02748 | −0.02813 | 15/19 |
| Kelly | Exchange D-opt | −0.03225 | [−0.05638, −0.00805] | −0.02235 | −0.02273 | 16/19 |

The primary mean regret fell from 0.14115 / 0.14437 to 0.12848 in Townsend and from 0.20956 / 0.20334 to 0.17109 in Kelly. All 32 point differences across eight budgets, two studies and two comparators favored the proposed policy. The four integrated differences stayed negative after dropping any one protocol from the scored parents. The mixed decoder passed two comparisons. See [comparisons](results/reliability_design/leading/comparisons.csv), [budget curves](results/reliability_design/leading/means.csv) and [protocols](results/reliability_design/leading/protocols.csv).

Random priorities encountered one greedy tie across 807 distinct decision states in Townsend and two across 814 in Kelly. The exchange pass encountered no ties between improving replacements. All 6,400 final schedules matched the deterministic schedules. [Schedule digests](results/reliability_design/leading/schedules.json) are identical across the 32 permutations for each study.

### Implementing the continuous criterion

Use all available menu structures to estimate the coefficient once. If parent i has mᵢ options, give each unordered contrast a weight of 1 / (N × binom(mᵢ, 2)) over the N parents. Multiply each contrast vector by the square root of its weight to build X and S. With H = XXᵀ, set

$$
t=\frac{\langle H,S\rangle_F^2}{\Vert H\Vert_F^2\Vert S\Vert_F^2},\qquad
d=\frac{\Vert P_X U\Vert_F^2}{\operatorname{rank}(U)},\qquad
a=\max\{0,\sqrt{td}-\sqrt{(1-t)(1-d)}\}.
$$

Here U is an orthonormal basis for the leading eigenspace of S and P_X is the orthogonal projector onto the columns of X. The two fractions and the final objective are invariant to reversing any within-parent pair. A reversal conjugates S and H by the same diagonal sign matrix and applies that sign matrix to the rows of X and U. The coefficient a varies continuously with the fractions and becomes positive exactly when t + d > 1. The chosen schedule can change discretely as scores cross.

At selection time, recompute the weights only over the query parents. Let C map candidate contrasts to query contrasts under the original kernel and L under the direction-averaged ring-state kernel. For query weight matrix W, form the symmetric part of CᵀWL and replace its negative eigenvalues by zero to obtain B. Write R for the original contrast kernel over candidates with 0.25 added to its diagonal. Let bⱼ be the squared norm of the unweighted three-shell count contrast for candidate j divided by Rⱼⱼ. For a prefix J, use

$$
F(J)=(1-a)\left[\log\det R_{JJ}+\operatorname{tr}\left(R_{JJ}^{-1} B_{JJ}\right)\right]+a\sum_{j\in J} b_j.
$$

At each greedy step maximize the increase in F over eligible candidates on unused backbones. During the forward exchange sweep, maximize the sum of F over the eight nested prefixes by replacing one slot at a time. A single orientation reversal changes neither the determinant nor the trace. Reversing a candidate also leaves its squared NH norm unchanged.

### Identity audit

Combining parent and variant roles, Townsend had 1,643 distinct molecule IDs, 1,643 canonical isomeric graphs and 305 backbone IDs. Kelly had 1,102, 1,102 and 185. Every cross-study intersection was empty. The [identity audit](results/reliability_design/identity_audit.json) covers the historical labels in B114a through B114d. Both studies were reused in method development. This audit establishes separation of the recorded entities. Independent validation requires additional outcomes.

## Reproduction

Run from `B_PAMPA` with the frozen tables. Each benchmark call below creates one fresh directory. The last two checks use the saved results under `results/reliability_design`.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d)
python scripts/reliability_design.py --phase reliability --out "$out/a"
python scripts/reliability_design.py --phase magnitude --out "$out/b"
python scripts/reliability_design.py --phase second_exchange --out "$out/c"
python scripts/reliability_design.py --phase angular_exchange --out "$out/d"
python scripts/reliability_design.py --phase leading_exchange --out "$out/e"
python scripts/reliability_design.py --phase identity --out "$out"
python runs/reliability_verify.py
python runs/reliability_geometry_audit.py
```

The final [replay](results/reliability_design/verification.json) removed all archived predictions from both candidate tables and recovered all 160 method-by-study schedule digests and 20 CSV files. These counts include controls, sensitivities and repeated tie permutations. The [geometry audit](results/reliability_design/geometry_audit.json) compared 540,367 greedy increments with direct determinant and trace evaluations. The largest absolute error was 1.67 × 10⁻¹⁵. Independently permuting the candidate list and reversing random pair orientations in each fold preserved all 200 final B114e orders.

The initial choice of representations and the decision to combine them followed results from both development studies. The reported reweighting intervals describe variation over query protocols for fixed schedules. They do not account for searching multiple selectors.
