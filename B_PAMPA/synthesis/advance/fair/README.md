# Exact budget protection for disjoint groups

Read [the proof and interpretation](fair.tex) with Sections S7–S8 and S13–S14 of the supplementary material. All six campaigns reuse existing public outcomes. The guard of 1/4 is illustrative. No test of new measurements or monetary benefit is claimed.

## What changes

For each group the fixed initial choice is its first stored candidate. A protected point update selects the best purchased product if the plan opens the group, retaining its leader otherwise. Every prefix includes its leader. Whenever a transfer uses interval evidence, require strict lower-versus-upper separation. Expectations in the guaranteed ratio are over the proposed lottery. A single run can occasionally miss the entire gain of a group.

* With a universal group-wise floor, counts of purchased challengers plus the opening cost suffice to solve the worst case. The code in count_game.py puts flow on group and cumulative cost states. Its transition probabilities describe which challenger count to draw, followed by uniform sampling without replacement within the group. Fill unused slots if exactly B products are required. The solver uses floating-point arithmetic.
* For these six portfolios the largest floor B/N is attained by rational lotteries over integer counts of whole groups of each size. The vector of counts is drawn first according to the stored weights. Within each size class take a uniformly random subset of that many groups. Static optimality forces all-or-none purchases with those marginals but does not specify the dependence across groups.
* At the smaller floor the optimization is over static lotteries subject to the previously estimated prefix order. The integrated gain is rounded to units of 1e-9. The mandatory release of one full prefix per four draws leaves three prefixes per group to allocate. A proposed optimum is accepted only when every schedule respects the budget, every group has the required full probability and the bound certifies the rounded objective exactly. The conditional loss evaluated on the recorded measurements is a separate quantity. A to P uses the second melting-point source tag for scoring. A same-tag row and a reverse direction are included separately.
* A simple alternative achieving the same floor draws the B/N whole-group lottery with probability N/(4B) and otherwise the old flexible list. Its expected empirical loss is a corresponding convex combination. The mixture has floor 1/4 because the flexible plan omits at least one challenger. The nominal optimizer can lose to this alternative on actual records. The floor concerns a single score table. No cross-tag guarantee follows.

## Reproduce from B_PAMPA

No downloads are needed to check the stored mathematical and statistical identities.

~~~sh
python -B synthesis/advance/fair/verify.py
python -B synthesis/advance/fair/count_game.py
python -B synthesis/advance/fair/count_game.py --sizes 3 4 --budget 4
~~~

For the complete computation obtain the same source caches as transfer and retention in synthesis/REPLAY.md. Substitute the actual cache paths if the earlier replays stored them elsewhere. The following uses the shell variable run from that file.

~~~sh
fair=synthesis/advance/fair
python -B "$fair/protect.py" --cache "$run/transfer_data" --rt "$run/rt_data" --out "$run/lotteries"
python -B "$fair/score_fair.py" --cache "$run/transfer_data" --rt "$run/rt_data" --plans "$run/lotteries" --out "$run/lottery_scores"
python -B "$fair/verify.py" --plans "$run/lotteries" --out "$run/lottery_scores"
diff -r "$fair/plans" "$run/lotteries"
diff -r "$fair/out" "$run/lottery_scores"
~~~

With no arguments the inputs for protect.py and score_fair.py default to synthesis/transfer/cache and runs/retention, and the outputs to the committed directories. The stored plans contain indices into the existing menus and rounded utilities. No source tables are redistributed. The LP solver can return a different rational whole-group representation in another software environment. Verify the budget and marginal checks before interpreting a difference.

## Files

* plans/*.json stores schedules as zero-based positions in the first field of each frozen menu. The utility and prefix arrays use the same group order. The listed optimal score and relaxed upper bound are four times the optimal expected total in billionths. Multiplying by four clears the one-quarter denominator for these cases.
* out/summary.csv records expected losses, hit rates and harmful switch rates. The latter are measured against the unmeasured leader. The rows full and zero report endpoints outside the common budget.
* out/groups.csv gives expected loss in each group. out/contrast.csv gives optimized quarter minus each comparator with 10,000 paired linked-scaffold resamples at fixed panels. Use task units within each row. These are descriptive ranges.
* verify.py rederives rational shadow prices from each panel's chosen and rejected marginal actions. Every unreserved action must maximize the same price-adjusted group score. This check uses no optimization library.
