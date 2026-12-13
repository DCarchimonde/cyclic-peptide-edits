# Which pairs are worth measuring for a site choice?

## Question and status

For a specified set of parent peptides, rank the experimentally observed alternatives for adding one backbone N-methyl group. With a fixed budget, select reference pairs on other backbones to minimize the permeability lost by choosing the wrong site. One pair costs two distinct variant measurements. No parent measurement is charged or used by the decoder. The analysis simulates measurements by looking up archived observations.

This is a **development experiment** on previously examined Townsend and Kelly data. Earlier work on [site-conditioned edit modeling](https://doi.org/10.1186/s13321-026-01315-1) and [action-robust experimental design](https://arxiv.org/abs/2612.11038) motivates keeping the claim narrow. The proposed contribution to evaluate is an analytic acquisition rule for a *fixed*, potentially mismatched linear site selector under paired assay costs and a nested backbone constraint. This document freezes the rule before the new local run. The two studies have informed development, so repeated splits cannot establish independent validation.

## Expected decision gain

Let $Y_S$ be the observed within-pair differences on a selected reference set $S$, and $D_i$ the true difference between two query options. In working world $w$, assume a centered joint Gaussian with covariance $R_w$ for $Y_S$, cross-covariance row $C_{wi}$ for $D_i$ against $Y_S$, and latent query variance $v_{wi}$. The frozen decoder uses $a_i=C_{0i}R_0^{-1}$ from the full kernel in *every* world. Its decision is the sign of $X_i=a_iY_S$.

For a binary choice the expected gain over a uniform selection is

$$
g_{wi}(S)=\tfrac12\,E_w[D_i\,\mathrm{sign}(X_i)]
=\frac{C_{wi}a_i^\top}{\sqrt{2\pi}\sqrt{a_iR_wa_i^\top}} .
$$

This follows by conditioning $D_i$ on $X_i$ and integrating the absolute value of a centered normal variable. An always-tied score gives zero. The numerator can be negative. A high-variance reference can actively mislead a mismatched decoder.

For three options, the expected gain of picking the largest score equals half the sum of the three pair gains. To see this, order the options by their scores, breaking exact ties uniformly. The sum of the realized pair gains is the true value of the top option minus that of the bottom option. Central symmetry gives opposite expected values for the two extremes. The expected uniform value is zero. For $n>3$, average this identity over uniformly sampled triples. Each pair then has weight $3/[n(n-1)]$. This is a design surrogate for larger menus. All actual options enter final scoring. The formula uses exact ties with a numerical zero-SD guard at $10^{-12}$. Measured loss uses the existing benchmark tie tolerance.

Each query parent has equal weight. Use the preceding within-menu weights $w_i$ including the parent factor. The design value is

$$
U(S)=\min_{w}\frac{\sum_i w_i\,g_{wi}(S)}
                       {\sum_i w_i\sqrt{v_{wi}/(2\pi)}} .
$$

The denominator is the gain of the perfectly informed binary or triple selector under that working world. A degenerate zero denominator contributes zero. This normalization compares fractions of available gain across worlds. The worlds are the archived full kernel, whole-product fingerprint changes modulated by parent similarity, and site environments modulated by parent similarity. The full kernel is their equal mixture. Every support difference has independent working noise variance 0.25, the existing ridge regularizer. These assumptions are models for acquisition, not measured noise estimates.

### Why D-opt can miss a useful measurement

Consider two independent reference contrasts with noisy variances 2.25 and 1.25. The query has variance one. Its covariances with the references are $(0,0.75)$ in the full model and $(0,1)$ and $(0,0.5)$ in the alternatives. With a single purchase, D-opt takes the first pair and obtains zero expected site gain. The proposed rule takes the second pair with worst normalized gain $0.5/\sqrt{1.25}$. If the actual covariance reverses sign outside the three worlds, that purchase can lose to D-opt. B54 checks both cases. This example establishes a possible mechanism only.

### Computing the acquisition

For each candidate $j$, compute $p=R_{0,SS}^{-1}R_{0,Sj}$, innovation $t=Y_j-p^\top Y_S$ and $b_i=(C_{0,ij}-C_{0,iS}p)/\mathrm{Var}_0(t)$. The updated score difference is $X_i+b_i t$. Under each alternate model, include $2b_i\mathrm{Cov}_w(X_i,t)$ in its variance. Dropping this term treats the innovation as independent in the wrong model. One small solve per prefix serves all remaining candidates. A direct solve checks the chosen prefix values.

Greedily extend to eight pairs, permitting one per de-N-methylated backbone. The minimum can change worlds along the path. The objective need not be monotone and no global optimum is asserted. A separate single forward exchange pass improves mean prefix utility for one arm and mean prefix log determinant for its D-opt counterpart, both with the original feasibility constraints.

## Locked comparison

* B54 checks exact identities, adverse signs, order reversals, rank-one updates and Gaussian simulations. B55 records the orders and SHA-256 before B56 computes any decision losses. Upstream panel construction checks whether the records are complete. Values and prior predictions are withheld from acquisition.
* Reuse the B51 splits and masks. Each study has 20 layouts of five protocol-blocked folds. Reference menus have exactly two options. Remove shared protocols, backbones, graphs and IDs. Reuse the same zero-prior full-kernel scorer in all arms. The budgets are 2, 4, 6, 8, 10, 12, 14 and 16 measured molecules per fold. A common nested schedule supplies the eight prefixes.
* B56 requires 192 archived matches covering both studies, four policies, eight budgets and three endpoints. Each of 32 random streams is evaluated before averaging. Large loss means regret at least $\log_{10}(2)$. The local ledger must match its commitment.
* **Only primary comparison** — robust_choice minus d_opt_binary in mean regret across all eight budgets. First average repeats within parent. Use equal weight per parent within each study. Negative favors the proposed design. Show both effects separately. No pooling to erase a sign reversal.
* **Provisional support** requires a difference below −0.0000001 in each study, the corresponding 97.5th percentile below zero under 5,000 paired protocol-cluster resamples, and negative differences under both protocol-equal and backbone-equal weighting. The tolerance screens numerical noise. It is not a practical benefit threshold. Inspect magnitude, individual curves and large losses before recommending deployment.
* B57 also reports the matched-world ablation, trace, nearest, random, both exchange arms, hits, serious losses, omission ranges and per-curve simultaneous bands. Robust exchange versus D-opt exchange tests sensitivity to the search heuristic. No secondary comparison replaces the primary result. A win against greedy D-opt alone cannot establish superiority over all optimized designs.
* Cluster intervals condition on the recorded schedules and scores. They exclude retraining and acquisition uncertainty. They cannot establish generalization to a population of laboratories. The two development studies are the scientific units for the two separate conclusions.

## Blind transfer and provenance

B58–B61 run independently of the B57 sign. External eligibility is reviewed without outcome values. Preserve the report and local commitments before receiving any measurements.

1. B58 searches the [ChEMBL data service](https://www.ebi.ac.uk/chembl/api/data/docs) for PAMPA assay metadata and publications from 2023 onward. It projects identifiers and structures only, pins the release per cache and reports request limits. A timeout can be resumed with the retained cache. One document and one assay must contain the explicit parent plus distinct products at two or more reversible ring backbone N sites. Screen whole and stripped graphs and similarity to the frozen archive. The short DOI exclusion list is not exhaustive.
2. B59 checks the [CycDelta manifests](https://github.com/cyclontx/CycDelta/tree/0a686c93f4b10fd3318e39f38893cdc9cbd0a848/data/data_split/holdout_split). Merz lacks an explicit assay method in the shared table. Nielsen uses CAPA. Both remain structural leads only. B60 projects structural and bibliographic fields from the [NPMMP archive](https://doi.org/10.1038/s41597-024-04302-z), keeping assay definitions separate. The file includes outcomes. The software downloads its bytes and ignores numeric assay values. This secondary macrocycle screen cannot supply a primary peptide result.
3. B61 checks B58 leads against both frozen reference collections. For every qualifying query separately, use each archived donor study in its own run. All eligible, identity-checked binary donors compete. Lock both methods' purchases before looking up donor values. Save choices and probabilities locally for every budget and both donors. Only hashes and counts return. Neither a convenient donor nor a convenient budget may be selected later. For an optional new structure file see below.
4. Before unblinding, independently audit all original paper IDs, study families, development notebooks, patents, earlier screens, reference collections and copies. Verify compound identity including chirality, peptide backbone, exact edits and a common PAMPA protocol, endpoint, units, censoring, replicate handling and completeness. Eliminate overlap with previously examined sources. Require no shared intact or stripped graphs and inspect close analogues. Reject sources used to develop the method. Retain an exclusion log. Freeze identifiers, eligibility, protocol and prediction hashes with an independent custodian. A local hash alone provides no evidence of timing.
5. For an eligible outside query collection, score each donor separately on complete panels. Report both all-budget paired regret differences, tie-aware hit rates, parent counts, independent backbones, source-level effects and all exclusions. A single eligible parent is a case study. Transfer from old donors only tests external *target* selection. To replicate the full within-study experiment, the new study also needs independent support and test pools with at least eight feasible disjoint binary donor backbones per test fold, multiple protocol groups and no endpoint reuse. Freeze that split before unblinding. No external validation score is produced by this batch.

### Optional independent structure intake

The Tokyo group reports [positional N-methyl analogues](https://www.jst.go.jp/kisoken/crest/evaluation/nenpou/2023/JST_1111115_21471125_2023_Sando_PYR.pdf) and [permeability data](https://www.jst.go.jp/kisoken/crest/evaluation/nenpou/2024/JST_1111115_21471125_2024_Sando_PYR.pdf). Original protocols, access and independence need confirmation. This is a lead, not a dataset used here.

Have a custodian prepare a UTF-8 CSV with exactly these columns, in order.

~~~text
document,assay,molecule_chembl_id,canonical_smiles
~~~

Use a bare publication DOI, a homogeneous assay ID, a unique opaque molecule ID and its isomeric SMILES including stereochemistry. The identifier column accepts local opaque IDs. Include the parent and every variant. Keep values and outcome-dependent identifiers out. For unpublished material with no DOI the automatic source gate stays closed pending a separately registered provenance protocol.

From B_PAMPA, only after receiving a structure table, run the following with a new output directory outside the repository.

~~~text
python -X utf8 scripts/blind_transfer.py --structures D:\Research\blind\structures.csv --out D:\Research\blind\seal_001
~~~

Keep the input, full local output and run commit together. No remote service receives the submitted molecules. The pinned public reference mirror may be downloaded if absent. No label release or experimental request is automated.
