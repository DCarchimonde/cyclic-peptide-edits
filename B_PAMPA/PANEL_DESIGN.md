# Which molecules should a reference experiment measure?

## Decision fixed for this run

For each query parent, select one of the observed single backbone N-methylation products. The loss is the observed log-permeability gap from the best available product, with uniform averaging across ties. An order supplies budgets of 2, 4, …, 16 distinct measured variants. The target population and the historical measurement table are fixed. All purchases are simulations on previously observed measurements.

The [earlier study](results/policy_review/README.md) asked whether individual changes to a D-opt schedule would transfer from one historical library to another. The primary comparison failed. This experiment changes the measurement allocation and which structural directions the design rewards. It tests separate hypotheses for each change.

* A reference parent with three assayed variants supplies two independent directions after removing a parent offset. Two such parents give four linearly independent within-parent contrasts for six measured compounds. Three binary parents give three. A larger number of contrasts does not guarantee better transfer.
* Ordinary D-opt rewards variation everywhere in reference space. We test a design that rewards volume in the component of that space visible through differences between query options. The comparison includes D-opt with exactly the same admissible measurements and search procedure.

The design draws on [experimental design for best-arm identification](https://papers.neurips.cc/paper_files/paper/2014/file/f8d84caae48546d0934d637ab54f7086-Paper.pdf) and [incomplete-block design](https://doi.org/10.1007/s42519-021-00215-x). The specific allocation and selection rule below is an experimental proposal. Neither priority nor performance is established.

## Structural objective and scoring

Let $K$ be the same structural Gram matrix as B51. Within each paid menu let $H$ contain orthogonal zero-sum rows with squared norm two. The second molecule contributes the difference between first and second. When adding molecule $m+1$ the new row computes $\sqrt{2m/(m+1)}$ times the mean of the previous $m$ values minus the new value, with the multiplier applied to the whole difference. Thus $H^\top H$ equals twice the within-menu centering matrix. A menu of size $m$ contributes $m-1$ rows. Orthogonality is a property of the contrasts and does not assert independent assay errors.

For query menu size $m$, use the same rows divided by $\sqrt{m-1}$. Stack these in $T$ so larger menus do not get extra weight just for having more alternatives. With $U$ the eligible reference rows and $Q$ the query rows, form

$$
P = K_{UQ} T^\top (T K_{QQ} T^\top + \lambda I)^{-1} T K_{QU},
\qquad \lambda=0.25.
$$

$P$ is a regularized projection Gram matrix, the covariance of reference conditional means under a Gaussian working model with noisy query contrasts. In particular $0\preceq P\preceq K_{UU}$. We never observe query outcomes to construct it. A reference direction with zero covariance against all query contrasts has zero projected variance. The objective could still prefer the wrong references if its structural assumptions fail.

For each purchased prefix $S$, evaluate $\log\det(I+H M_{SS} H^\top/\lambda)$, with $M=P$ for projected designs and $M=K$ for ordinary D-opt. Maximize the sum over all eight nested prefixes. Compare hypotheses by **observed selection loss**, not the objective values on different matrices.

All methods make predictions using $K_{QS}H^\top (HK_{SS}H^\top+\lambda I)^{-1} H y_S$ with zero prior. Only the purchased variants enter $y_S$. The model is invariant to a common shift of a parent's measurements. A binary-only order recovers the original pair decoder. The regularizer is a modeling convention, not an estimate of laboratory variability.

## Feasible orders and controls

Each step buys two new variants. Open one unused parent by choosing any two of its options, or spend both slots on the existing parents. An extension can add a third option to each of two parents or two further options to one. Every active parent has at least two paid variants at every evaluated prefix. A backbone can supply at most one parent. Exclude query protocols, backbones, compound identifiers, graph identities and references with ambiguous backbone assignments. Recheck these rules at readout. No query parent is directly purchased.

The deterministic beam retains six leading partial schedules plus up to two representatives with spare options for later batches. The same reserve rule applies to pair-only restrictions. Schur complements give conditional information increments. A direct determinant verifies the selected prefix totals. A beam search is approximate. Only the specified nested schedules are compared.

| Schedule | Criterion | Eligible reference choices |
|---|---|---|
| projected_panels | Projected volume | All openings and extensions |
| volume_panels | Ordinary D-opt | Same openings and extensions |
| projected_pairs, volume_pairs | Projected or ordinary | Any two from a menu, no extensions |
| projected_binary | Projected | Only original two-option menus |
| d_opt_binary, d_opt_exchange | Original greedy and exchange D-opt | Original two-option menus |
| learned_swap, query_trace_binary | Locked B70 controls | Original two-option menus |

B74 checks algebra on synthetic inputs locally. B75 locks all 200 schedules before B76 scores them. Existing benchmark ingestion verifies complete records. None of the five new acquisition rules use response values. Four B70 orders are read only for controls, using a fixed plan hash. Reproduce 192 B71 endpoint values. This experiment requires the completed local B68 run and is an incremental research workflow.

## Interpretation

The principal outcome is average regret over eight budgets, with 20 repeated protocol-blocked five-fold layouts averaged within parent. Each parent has equal weight within study. The studies have 636 and 458 parents. Compute differences jointly, keeping all arms and budgets paired. Apply 5,000 protocol cluster reweightings plus backbone sensitivity checks.

* Internal support requires lower integrated regret by more than $10^{-7}$ against **each** of the original two D-opt controls and the matched volume_panels baseline, in both studies. All six protocol upper 97.5% limits must be negative, with negative protocol-equal and backbone-equal differences. The tolerance screens numerical noise.
* Reuse support checks projected_panels against projected_pairs in both studies under the same sign and interval rules, with at least one actual extension in each study. Report whether the additional opportunity was used and how often. This comparison concerns the policy allowed to extend, including its resulting search paths.
* Neither the two studies nor repetitions of their folds supply independent confirmation. Intervals condition on recorded decisions and schedules. Individual budgets, subgroups and secondary contrasts cannot rescue a failed primary rule.
* B73 runs after the new schedules are locked. It uses outcomes retrospectively to compare the best single order per fold among B68 proposals with the best of two anchors and with the actual policy. The hindsight result is an opportunity bound within the finite set, unavailable to a deployed selector. It supplies no information to B75.

## Source discovery only

B77 attempts a local inventory of the public [workbook](https://pmc.ncbi.nlm.nih.gov/articles/PMC13661285/) using sheet ordinals, declared dimensions and fixed text markers. The cache contains raw material and must remain local. CAPA, intracellular uptake and PAMPA are distinct endpoints. A second lead is listed by the [Tokyo group](https://park.itc.u-tokyo.ac.jp/sandolab/publication_e.html) under DOI 10.26434/chemrxiv.15002828. The assay and usable variant structure for this task remain unconfirmed.

B78 searches Europe PMC bibliographic metadata and filters registered sources and earlier cached ChEMBL articles. Prior exposure, articles lacking DOI, overlapping investigators, reused measurements, structure identity and protocol comparability require review. No new source is accepted or scored automatically. A single independently measured site panel could illustrate transfer, but the full budget comparison requires enough independent reference menus, query parents and separable protocols. Freeze the new design and controls before unsealing external measurements.
