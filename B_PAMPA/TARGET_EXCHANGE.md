# Reference measurements with a lower bound on each prefix

## What the previous run ruled out

The [B57 comparison](results/choice_review/decision_effects.csv) was evaluated on the user's Windows system. The frozen three-world acquisition rule lost to greedy D-opt in both development studies. New minus D-opt integrated regret was +0.023069 for Townsend and +0.005499 for Kelly. The paired protocol reweighting intervals were [+0.013369, +0.033729] and [−0.020761, +0.029718]. B55 changed the final set in all 200 folds. B56 reproduced all 192 control entries. One extra exchange pass did not reverse the direction against the comparably optimized control.

The working prior can overvalue a reference that is weak in practice. This experiment asks whether allowing targeted exchanges only near a high-information design improves site selection. The bound applies to a model quantity. Measured decision quality remains an open empirical question.

## B62–B63 design

Use the unchanged B51 kernel and the [paired decision benchmark](CHOICE_DESIGN.md). Let $S_k$ be the first $k$ distinct reference pairs, $D_k$ the original greedy D-opt prefix, and $\lambda=0.25$ the working variance of a paired measurement. For the latent within-pair contrast kernel $K$ define

$$
V(S)=\log\det(I+K_{SS}/\lambda).
$$

For a query parent with $m$ options form $m-1$ orthogonal centered site contrasts using Helmert rows scaled by $\sqrt{2/(m-1)}$. The resulting Gram operator is $2(I-11^\top/m)/(m-1)$, equal to the **average** outer product of the unordered pair differences. Thus the two-site case is the original signed site difference and the normalization avoids counting a large menu once per possible pair. Independent working noise with variance $\lambda$ is also applied to each transformed query coordinate. This query noise is a design convention. It does not introduce an observed assay into planning.

For query view $g$ let $Q_g$ be the covariance of these noisy target contrasts, $C_g$ their cross-covariance with all reference contrasts, and $R=K+\lambda I$. Build $R_g=R-C_g^\top Q_g^{-1}C_g$. Gaussian mutual information for a fixed set is

$$
I_g(S)=\tfrac12 [\log\det R_{SS}-\log\det (R_g)_{SS}].
$$

The views contain the complete target set and each nonempty set formed by dropping one target protocol. Neither reference eligibility nor outcome data change between views. With a single target protocol only the full view is defined. The primary design seeks to increase

$$
\min_g \frac{1}{8}\sum_{k=1}^8\left[I_g(S_k)-I_g(D_k)\right]
\quad\text{subject to}\quad V(S_k)\geq 0.99 V(D_k)\quad(k=1,\ldots,8).
$$

Start at the original greedy D-opt order. Visit each position once in forward order. Keep one pair per backbone. Test all replacements, including the incumbent, and take only a strict improvement of the objective satisfying every affected prefix constraint. Evaluate determinants with Schur complements and verify the final values directly. This is a local search. The incumbent provides a zero-gain starting point and is always feasible. There is no guarantee on measured regret. The 99% floor is a prespecified conservative choice for this follow-up, without a threshold sweep.

Mutual information and query-targeted active learning have precedents in [Gaussian process sensor placement](https://jmlr.csail.mit.edu/papers/v9/krause08a.html) and [transductive active learning](https://openreview.net/forum?id=tZtepJBtHg). The hypothesis here concerns the combination of site contrast normalization, a volume floor on every prefix and protocol-deletion comparisons relative to the same D-opt order. No priority claim is made.

## B64 readout

B62 runs local algebra checks including basis invariance, protocol omission and direct determinants. B63 verifies the B55 order commitment or rebuilds the same structural orders from the frozen inputs. It independently reconstructs the greedy anchor, verifies reference identity constraints and saves a new hash before any new evaluation. Acquisition never receives numerical observations. B64 uses the existing B51 full-kernel decoder, zero prior, all target options and benchmark ties.

The four new arms form a two-by-two comparison of the information floor and protocol omissions. The primary uses both. The other four arms are greedy D-opt, D-opt with a forward exchange pass, the previous robust rule and trace. Reference costs remain two molecules per step for all methods. B64 must reproduce 192 archived B57 entries covering the four old policies, two studies, eight budgets and three endpoints.

Only the primary arm can receive internal support. It must reduce mean regret averaged equally across the eight budgets relative to **each** D-opt control in **each** study. All four contrasts require a difference below −0.0000001, a negative 97.5th percentile under 5,000 paired protocol cluster resamples and negative estimates under equal protocol and equal backbone weighting. This is a conjunction. Secondary arms, subsets and individual budgets cannot rescue a failed result. The numerical tolerance has no biological interpretation. Report effect sizes even when the rule passes.

The costs table separates the frequency of gains and harms from their magnitude, including an audit of B55. A decision is one parent in one layout at one budget. These observations are dependent. Saved and lost regret are averaged over all decisions, with zero contribution from the opposite direction. The difference must reconstruct overall regret change. Large loss retains the prior cutoff of log10(2). As before, intervals condition on observed schedules and scores, with no re-selection. Prior development on these studies precludes a confirmatory external claim.

## B65–B67 external records

* B58 found three menus, all from the previously used Ly study. B59 found no explicit or inferred menus. B60 found eight explicit semipeptide or macrocycle menus. Six had no exact whole or stripped graph matches in either archive. All six trace to [L’Exact et al.](https://doi.org/10.1016/j.bbamem.2023.184196). These share some compounds. They represent one secondary study and cannot count as six independent tests or as the primary within-study peptide replication.
* B65 replays the pinned [NPMMP-DB](https://doi.org/10.1038/s41597-024-04302-z) structure-only projection, checks source bytes and both B60 reports, and audits stereochemistry, ring edits, shared entities, scaffolds and similarity flags. It commits predictions for all six panels separately, including flagged ones for transparent review. Each panel has its own legacy donor budget. Two donor studies, four rules, eight costs and 14 options yield 896 option-level records. The registry comparison is the new design against greedy D-opt. Each query here has only one protocol, so this transfer test cannot isolate robustness to protocol omissions.
* B66 extends the public ChEMBL keyword search through 2022 and earlier. It keeps assay groups separate and distinguishes explicit from inferred parents. B67 checks explicit leads against both archives before sealing the four rules. An empty complete search can succeed with zero qualifying panels. A retrieval failure is recorded separately. The search covers dated records indexed under the specified keywords and may miss other studies.
* No external outcome value is selected for analysis. The upstream NPMMP file contains outcomes and is projected locally onto a fixed set of metadata and structure fields. Keep commitments and local predictions. Confirm original source and method, eligibility, related publications, structural identity, prior use, matched assay conditions, units, detection limits, deduplication and who has seen the outcome data before independent adjudication. A local hash identifies a file and cannot establish a blinded chronology on its own. No validation result is produced here.
