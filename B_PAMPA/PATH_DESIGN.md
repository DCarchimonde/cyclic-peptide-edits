# How should a measurement schedule balance structural coverage and predicted decision value?

## The question after B89

[The previous run](results/transport_review/README.md) selected references by maximizing predicted value across eight budgets. On Townsend the very first choice already lost ground. Here the first pair is fixed to the original greedy determinant design. For the remaining choices, a path must keep both its predicted decision value and its information volume competitive at every budget. No target response is used to decide whether to switch strategies. The design is static.

This is a development experiment motivated by those earlier outcomes. A win on these data would need a separately acquired evaluation. The algorithm combines established ideas from multiobjective optimization and dynamic programming. Its novelty and empirical benefit remain open.

## B93 and B94

Use the original 20 five-fold layouts in each study. In each fold rebuild the [B88 shortlist and its signed moment surrogate](TRANSPORT_DESIGN.md) from the archived opposite-study bank. Include both full original determinant schedules, then add references from the B88 greedy utility list and its single-pair ranking. The target width is 12 unless the original union is larger. Retain the entire union up to 16. Within any selected set use each backbone at most once. The budget for a set of size k is 2k variant measurements.

Let $V(S)$ be the B88 predicted decision utility, and $L(S)=\log\det(R_{SS})$ for the same reference contrast kernel including ridge 0.25. Define $\mathcal F_k$ as the feasible size-k sets containing the first reference of greedy D-opt. For either score $f$ compute the fraction of these sets scoring no higher than the current set.

$$
p_f(S)=\frac{1}{|\mathcal F_k|}\sum_{T\in\mathcal F_k}1\{f(T)\le f(S)\}.
$$

Round to 12 decimals before computing ranks. Equal scores receive the same upper rank. A constant criterion imposes no penalty. At the fixed first step both ranks equal one, and the measured performance is still counted in the endpoint. Ranks are relative to the finite set at the same budget. They give no absolute lower bound on decision quality or determinant efficiency.

For a nested order $S_1\subset\cdots\subset S_8$, first maximize the smallest rank across both objectives and all eight budgets. Among orders attaining this floor maximize the sum of both ranks over all budgets. Use the fixed enumeration order to break remaining ties. This avoids specifying a tolerance on the loss of volume or an exchange rate between predicted utility and volume.

1. Set $b(\varnothing)=1$. For a reachable set, $b(S)=\min(p_V(S),p_L(S),\max_{j\in S} b(S\setminus\{j\}))$. Unreachable predecessors have value $-\infty$. The largest terminal value gives the optimal floor.
2. With this floor fixed, exclude every node below it and solve an additive longest-path problem using the mean of the two ranks as node value. This second pass keeps paths whose smaller intermediate bottleneck can still attain the terminal optimum with a better sum.

The recursion is exact on this shortlist because every path ends at one of its enumerated predecessors, and extending a path can only decrease its minimum. B93 compares a small instance to all admissible permutations, including a repeated-backbone constraint, free and fixed openings, and tied ranks. B94 checks direct scores along chosen paths and verifies both previous unconstrained additive optima. Orders are recorded and hashed before B95.

## Prespecified contrasts

| Policy | What changes |
| --- | --- |
| balanced_path | Sole primary. Greedy opening and two-pass rank optimization |
| free_path | Free first choice with ranks over all feasible sets at the same budget |
| locked_transfer | Greedy opening, then maximize summed raw utility |
| locked_volume | Greedy opening, then maximize summed log determinant |
| rank_sum | Greedy opening, maximize mean rank without a minimum-rank constraint |
| geometry_path | Same rank rule with the B88 geometric surrogate in place of fitted moments |
| transport_dp | B88 archived unrestricted utility schedule |
| d_opt_dp | B88 archived unrestricted log determinant schedule in the same pool |
| d_opt_binary, d_opt_exchange | The two original controls retained unchanged |

Comparing locked_transfer with transport_dp isolates the opening constraint under the old objective. Comparing balanced_path with rank_sum isolates the bottleneck rule. Comparison with free_path also changes the conditional rank universe. The common shortlist can already reflect donor information. Geometry and volume comparisons within it only isolate scoring after pool formation.

## B95 and B96

Replay the two historical determinant controls and both archived DP schedules against 192 B89 summaries. Use the unchanged kernel ridge decoder on observed paid contrasts. For each parent the primary loss is the difference between the best measured site and the recommended site in log permeability, averaging the benchmark tie rule over tied options. Average over all eight budgets and repeated layouts, then equally over parents in each study. Use all query options. A negative policy minus control difference favors the policy.

For each of two studies and each original control require a difference below −0.0000001, a negative upper bound of the 95% protocol reweighting interval and negative differences under equal weighting of protocols and of backbones. Keep 5,000 paired draws and the original clustering. All four checks must pass. The intervals condition on the layouts and schedules. Repeated folds do not provide new independent studies or adjust for development across batches.

Report the count of these four checks separately from the count of lower mean losses. Record two secondary gates against both DP volume controls and against geometry_path, respectively. Neither gate, a single favorable budget, nor a favorable exploratory policy replaces the primary gate. Stop short of a superiority claim if the primary fails. If the primary passes, keep all orders frozen and assess the secondary gates and source independence before further interpretation.

B96 runs after scoring. At the first purchase it reports reference reuse, availability, effective count and realized regret ranks. It also compares the predicted top 1%, 5% and 10% against the eligible pool and a hindsight bound. Ties at the boundary share fractional mass. These diagnostics never change the schedule.

## B97 and evidence status

Review only the [remaining workbook](https://doi.org/10.1021/acs.jmedchem.4c01956) from B90. The publisher lists PAMPA and MDCK in the spreadsheet, so assay identity must be established per series. Require the archived size and hashes. Record each original archive predicate, then stream only allowlisted workbook XML with separate byte, event and time limits. Do not open media or evaluate formulas. No numerical assay outcomes are extracted. A technical OK can mean no named structure column.

Require documented series and assay identity, a confirmed parent with comparable single edits, an audit against all development sources including older versions and structures, and a locked acquisition and scoring plan before any external evaluation. A small menu that cannot support the reference budget can at most address site ranking. B97 cannot certify independence or count an external win.

## Running this continuation

Use the original Windows B86 output in place, including both local moment banks, moment status and training summary, and the frozen orders. File hashes identify this exact run. A regenerated bank on a different system may have a different byte hash and trigger a provenance review. The return ZIP deliberately excludes full message banks, schedules and parent-level ledgers. See [local instructions](LOCAL_RUN.md).
