## Supplementary structural audit

The B125 schedule check showed identical greedy and exchange D-opt orders. The two Marelli enantiomeric backbones were both selected by the aligned policy whenever available. Before calculating policy losses we therefore added two supplementary checks.

1. Enumerate all feasible subsets for each budget and solve both nested objectives by dynamic programming. Also maximize D-opt independently at each budget, releasing the requirement to retain earlier measurements. This last sequence of sets requires separate budgets and is a comparator for a fixed total cost.
2. Keep all queries and allow at most one reference per connectivity, ignoring stereochemistry. Repeat the paired comparisons with the same eight pairs. Each decision still uses the chiral kernel.

For objective f, a sequence ending in option j with set S earns f(S) in its last step. Its best earlier sum is V(S minus j). Maximizing over last options gives the optimum recursively, starting at zero for the empty set. Downward closure of the backbone restriction makes every predecessor feasible. We enumerate feasible sets by cardinality and check each reconstructed optimum directly, with numerical objective tolerance 1e-10. Gap columns in gaps.csv compare the optimal average of eight utilities with the schedule under test. The fixed columns describe individual-budget optima on log determinant. Test the solver with python scripts/exact_prefix.py.
