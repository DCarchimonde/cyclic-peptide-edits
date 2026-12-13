# Can four paid measurements improve the choice of the next twelve?

## Scope

This is a development protocol on Townsend and Kelly. Both studies informed earlier choices, including this question. It simulates purchases from archived observations. No new assay is requested. The previous [panel experiment](results/panel_review/README.md) lost to both original D-opt designs. The B73 hindsight analysis found scope to improve those choices. It could not tell which change to make prospectively.

The experiment builds on [correlated knowledge gradient](https://people.orie.cornell.edu/pfrazier/pub/CorrelatedKG.pdf) and [batch knowledge gradient](https://arxiv.org/abs/1606.04414). The proposed change for this problem is to buy two fixed reference pairs, then use their observed contrasts to select a whole nested completion by its value for future site choices, averaged over six remaining budgets. The method uses one round of feedback. No claim of methodological priority follows from this formulation.

## Information and costs

Use the same 1,094 parents, two studies, 20 repetitions of five folds per study, and within-study identity and backbone exclusions as B68. Each design buys one pair of variants on a new reference backbone per stage. No parent response is used. The held-out variant structures are known. Their outcomes enter scoring only after the fold plans are locked. Prior files containing old metrics are checked for identity and used to replay prior controls. No retrospective best orders enter acquisition.

B80 reuses the 6,110 structural proposals across the 200 B68 folds, including both D-opt orders. In each fold, restrict to the proposals with exactly the ordered first two pairs of greedy D-opt. Observe those two contrasts and select one compatible completion. Keep the chosen order at every subsequent budget. Every design pays for its own measurements. A second round of ordering may have a real turnaround cost, which this equal-molecule benchmark does not count.

## Value calculation

Let $G$ denote the covariance of the eight reference contrasts and $C$ the query variant versus reference contrast cross-covariance under the existing structure kernel. For each order form $LL^\top=G+0.25I$ and $B=CL^{-\top}$, subtracting the mean of each column of $B$ within each query menu. Centering cannot change a choice. Whiten the two measured contrasts using the leading block of $L$ and scale them to unit root mean square. Leave an all-zero pilot at zero. This plug-in amplitude estimate from two observations is a working assumption and cannot calibrate assay uncertainty.

For each prefix $k=3,\ldots,8$ the projected centered score vector is

$$
m_k = B_{:,1:2}z + B_{:,3:k}\epsilon_{3:k},\qquad \epsilon\sim N(0,I).
$$

Use the mean of the expected within-menu maxima across query parents and these six prefixes. Under the working model, the expected best true score for a fixed query is common to every completion. Maximizing the expected best posterior mean therefore targets lower expected opportunity loss. The two initial budgets are identical within the eligible set. For two sites the centered maximum has mean $E|N(m,s^2)|/2$, computed analytically. For larger menus, integrate the maximum over all sites using 128 scrambled Sobol vectors and their negatives. Share these points by position across proposals. Use seed 79013 and report action agreement with 79019 separately. An absolute tolerance of $10^{-12}$ breaks ties by stored proposal order. B79 checks the mathematics locally on artificial arrays before B80.

## Comparisons fixed in advance of the local run

| Policy | What changes |
|---|---|
| conditional_swap | Primary two-stage policy described above |
| blind_swap | Same pilot and eligible set. Integrate over all innovations without seeing pilot responses |
| flip_second | Negate the second measured contrast for acquisition only |
| exchange_pilot | Rebuild the eligible set using the exchange D-opt pilot and its own responses |
| one_step | Use only the expected maximum at the next pair and commit to the first tied completion |
| learned_swap | Replay the earlier cross-study policy |
| d_opt_binary, d_opt_exchange | Original greedy and exchange D-opt controls |
| query_trace_binary | Original query-trace control |

All decoders see only actual purchased responses at each prefix. B81 verifies 192 reference values including hit and large loss. At each budget, regret is the measured best log permeability in the query menu minus the measured log permeability of the chosen variant, averaging over ties. Average the eight budgets from 2 through 16 molecules equally. Each query parent has equal weight within study. Report hit rate and frequency of large losses separately.

For internal support, the primary policy must beat both original D-opt controls in each study. Each of the four integrated regret differences must be below −1e−7, its upper 95% protocol reweighting limit below zero, and its equal-protocol and equal-backbone differences negative. A separate feedback check applies the same rule against the blind and flipped alternatives in both studies. Neither a secondary comparison nor a single budget can replace the primary criterion. Intervals reweight clusters holding orders fixed. They cannot quantify uncertainty from method development, adaptive model selection or new studies.

B82 runs after B81. It recomputes the best retrospectively attainable loss using one common plan per fold, with and without the fixed pilot. The difference quantifies the cost of committing to the pilot. Excess loss above the restricted minimum measures the remaining selection gap. Neither minimum is deployable performance.

## External search kept separate from modeling

- B83 checks short identifiers around the assay headings in the [B77 workbook](https://doi.org/10.1038/s41589-026-02237-7). A shared identifier can refer to different molecules in different sheets.
- B84 follows the 85 B78 DOI leads through [PMC public metadata](https://pmc.ncbi.nlm.nih.gov/tools/pmcaws/), version 1 only. It checks the header vocabulary in up to 16 small workbooks. Missing metadata, unavailable versions, file size limits and absent headings remain unresolved.
- B85 attempts structure-only projections from unique, exact B83 ID links and up to 12 CSV or TSV files. It selects only named structure and restricted identity fields. For the [mixed-series ACS supplement](https://doi.org/10.1021/acs.jmedchem.4c01956), only clearly marked JF-10c and JT-7 subsets are screened, separately. Source records may contain outcomes. The scripts do not fit to, score against or return those values. An absence of recognized labels is inconclusive.
- The B59 reversible edit and overlap checks separate explicit and inferred parents. Even an apparently disjoint group requires provenance, protocol, endpoint, stereochemistry, scaffold proximity, prior use and sufficient independent reference and query units to be checked. A single positional example cannot validate a measurement design. The validation counter is fixed at zero for this discovery run. Keep all outcome columns sealed until a separate validation protocol and source list are frozen.
