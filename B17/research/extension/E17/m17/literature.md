# Item 17 | Acquisition rules for a single shared measurement budget

15 December 2026 · Methods and source audit for `design17.py`

## What is comparable

Each group has a distinct predicted ranking. A purchase contains rank 1 and at least one challenger. A skipped group recommends rank 1 for free. A purchased group recommends the highest observed score among its purchases. Each complete list costs exactly \(2G\) measurements. An integer dynamic program optimizes each additive score over all allowed subsets and again over rank prefixes. Each fitted model and all lists are fixed before replay. A score rewards an action under a model. Observed regret, exact hits and least gain assess the resulting list under the common recommendation rule.

Let \(Y\) be the standardized Gaussian scores of one group, \(\mu_1=\max_i\mu_i\), \(\Sigma=0.75 K+0.25 I\) with unit diagonal, \(M=\max_iY_i\), \(M_S=\max_{i\in S}Y_i\) and \(H=\Sigma_{SS}\). The implementation uses 4,096 scrambled Sobol points and their antithetic partners, shared across the group's actions. A skip scores zero except for qPO. The group scores are summed. This is a one-batch adaptation of the acquisition criteria. Repeated fitting, response-dependent acquisition and continuous acquisition optimization are outside this comparison.

## Implemented criteria

| Score | Local objective for a nonempty set | What its comparison captures |
|---|---|---|
| qPO [1] | \(\Pr(M_S=M)\). A skip earns \(\Pr(Y_1=M)\). | The event counts each draw once. With a unique maximum it sums individual winner probabilities. This recovers the Hit objective under these group rules. |
| Expected best [2] | \(U(S)=\mathbb E[M_S]-\mu_1=\mathbb E[M_S-Y_1]\). | Maximizes expected score with a measured leader. It recovers the Flexible objective. The second equality uses linearity, without independence. |
| Fixed-incumbent qEI proxy [2,3] | \(\mathbb E[(M_S-\mu_1)_+]\). | The best predicted mean substitutes for a known incumbent. A skipped group receives no improvement option. |
| Parallel knowledge gradient, qKG [4] | \(\mathbb E[\max_j\mathbb E(Y_j\mid Y_S)]-\mu_1\). | The acquisition score values the option to recommend a candidate outside the measured set. The actual evaluation keeps the measured winner. |
| GIBBON [5,6] | Batch approximation to information about the optimal **value**, including the within-batch correlation determinant. | Uses maxima of correlated group draws in place of the paper's Gumbel sampling step. The score can be negative. Exact mutual information is nonnegative. |
| Contrast VTL [7,8] | Mean reduction in variance across all within-group pair differences. | Targets comparison uncertainty. The design adapts the trace criterion to contrasts and enumerates batches. |
| Regularized log determinant [9] | \(\tfrac12\log\det(I+H)\). | Information about the latent Gaussian scores under hypothetical independent unit-variance noise. The regularizer belongs to this criterion only. Recorded measurements remain unchanged. |

qPO and expected best serve as implementation checks against existing objectives, including when tie-breaking changes the chosen maximizer. The two action spaces are restrictions on each criterion. Neither duplicate objectives nor repeated forecasts on identical groups supply independent validation.

## Identities and limits

For the fixed-incumbent proxy, \(\mathrm{qEI}(S)=U(S)+\mathbb E[(\mu_1-M_S)_+]\). Under exact observation in qKG, the posterior means of measured compounds equal their scores, so \(\mathrm{qKG}(S)=U(S)+\mathbb E[(\max_{j\notin S}\mathbb E[Y_j\mid Y_S]-M_S)_+]\), with zero extra term for a complete group. Both acquisition scores thus exceed or equal \(U\). This ordering says nothing about the observed regret of their selected lists. qLogEI [3] improves numerical behavior in acquisition optimization. Optimizing a sum of separate group log scores would change the budget objective. The implementation directly enumerates finite-set qEI values and does not run qLogEI.

For GIBBON, use Definition 4 of [6] with noiseless observations, \(\rho_i=1\), \(\gamma_i=M-\mu_i\), and \(\lambda_i=\phi(\gamma_i)/\Phi(\gamma_i)\). The score is

\[
  \tfrac12\log\det H
  -\tfrac12\sum_{i\in S}\mathbb E_M\log\{1-\lambda_i(\gamma_i+\lambda_i)\}.
\]

For VTL, the reduction in covariance after observing \(Y_S\) is \(\Delta=\Sigma_{:S}H^{-1}\Sigma_{S:}\). For \(n\) candidates the average over unordered pair differences is \((n\,\mathrm{tr}\Delta-\mathbf1^\top\Delta\mathbf1)/\binom n2\). This follows by summing \((e_i-e_j)^\top\Delta(e_i-e_j)\). The group average prevents larger groups receiving more weight merely from having more pairs.

### Related entropy methods outside the executed comparison

Parallel predictive entropy search (PPES, also called qPES) [10] targets information about **which candidate wins**. MES [5] targets the **maximum value**. Joint entropy search [11] targets **winner and value together**. GIBBON is a tractable approximation in the second family. These quantities are distinct from the probability of purchasing the winner. On a finite grid with continuous, nondegenerate Gaussian scores and noiseless readings, \(I(Y_S;M)\) is infinite for any set with positive probability of containing the winner. The event \(M=M_S\) has positive probability jointly but zero probability under independent marginals. The same issue applies to the joint target. A direct finite estimate would require explicit binning, observation noise or another approximation. Information about the winner's discrete index alone is bounded by \(\log n\).

## Primary sources and verification

The journal and proceedings pages identify the published versions. DOI links marked “arXiv” identify manuscript records. TALK is a November 2026 preprint. All 11 listed DOIs returned HTTP 302 from doi.org, and titles matched Crossref or DataCite metadata on 15 December 2026. Publisher access can vary. These references support the methods and their distinctions, without implying a universal performance ranking.

1. Fromer J et al. [Batched Bayesian Optimization by Maximizing the Probability of Including the Optimum](https://pmc.ncbi.nlm.nih.gov/articles/PMC12573218/). *J Chem Inf Model* 65, 4808–4817 (2025). [DOI](https://doi.org/10.1021/acs.jcim.5c00214).
2. Ginsbourger D, Le Riche R and Carraro L. [Kriging Is Well-Suited to Parallelize Optimization](https://link.springer.com/chapter/10.1007/978-3-642-10701-6_6). *Computational Intelligence in Expensive Optimization Problems*, 131–162 (2010). [DOI](https://doi.org/10.1007/978-3-642-10701-6_6).
3. Ament S et al. [Unexpected Improvements to Expected Improvement for Bayesian Optimization](https://proceedings.neurips.cc/paper/2023/hash/419f72cbd568ad62183f8132a3605a2a-Abstract-Conference.html). NeurIPS (2023). [DOI](https://doi.org/10.52202/075280-0904).
4. Wu J and Frazier PI. [The Parallel Knowledge Gradient Method for Batch Bayesian Optimization](https://papers.neurips.cc/paper_files/paper/2016/hash/18d10dc6e666eab6de9215ae5b3d54df-Abstract.html). NIPS (2016), Eq. 4.1. [arXiv DOI](https://doi.org/10.48550/arXiv.1606.04414).
5. Wang Z and Jegelka S. [Max-value Entropy Search for Efficient Bayesian Optimization](https://proceedings.mlr.press/v70/wang17e.html). ICML, PMLR 70, 3627–3635 (2017). [arXiv DOI](https://doi.org/10.48550/arXiv.1703.01968).
6. Moss HB, Leslie DS, González J and Rayson P. [GIBBON: General-purpose Information-Based Bayesian Optimisation](https://jmlr.org/papers/volume22/21-0120/21-0120.pdf#page=12). *JMLR* 22(235), 1–49 (2021), Definition 4. [arXiv DOI](https://doi.org/10.48550/arXiv.2102.03324).
7. Hübotter J et al. [Transductive Active Learning: Theory and Applications](https://proceedings.neurips.cc/paper_files/paper/2024/hash/e17fe6fe9990fffb637b42c98c005515-Abstract-Conference.html). NeurIPS (2024). [DOI](https://doi.org/10.52202/079017-3961).
8. Huang Q, Shen A, Du J and Wang M. [TALK: One-Shot Batch Design for Protein Variant Effect Prediction](https://arxiv.org/html/2611.11141v1). Preprint, 8 November 2026. Batch ITL and VTL with greedy covariance updates in a protein prediction setting. [arXiv DOI](https://doi.org/10.48550/arXiv.2611.11141).
9. Srinivas N et al. [Information-Theoretic Regret Bounds for Gaussian Process Optimization in the Bandit Setting](https://www.dna.caltech.edu/Papers/Srinivas-2012-regret-TIT.pdf). *IEEE Trans Inf Theory* 58 (2012). [DOI](https://doi.org/10.1109/TIT.2011.2182033).
10. Shah A and Ghahramani Z. [Parallel Predictive Entropy Search for Batch Global Optimization of Expensive Objective Functions](https://proceedings.neurips.cc/paper/2015/hash/57c0531e13f40b91b3b0f1a30b529a1d-Abstract.html). NIPS (2015). [arXiv DOI](https://doi.org/10.48550/arXiv.1511.07130).
11. Hvarfner C, Hutter F and Nardi L. [Joint Entropy Search For Maximally-Informed Bayesian Optimization](https://proceedings.neurips.cc/paper_files/paper/2022/hash/4b03821747e89ce803b2dac590f6a39b-Abstract-Conference.html). NeurIPS (2022). [DOI](https://doi.org/10.52202/068431-0835).
