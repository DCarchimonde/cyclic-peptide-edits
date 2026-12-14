# Exact checks for sequential purchases with product sharing

The supplement [overlap.tex](overlap.tex) extends the rank game in [theory.tex](../../theory/theory.tex). It covers a uniform guarantee for all initial rankings, with unrestricted real scores. The first proposition allows arbitrary overlaps whenever three products at most can be purchased. The exponential clock bound can also certify larger panels. The component comparison assigns a separate budget to each connected component.

Use these commands from B_PAMPA.

~~~sh
python -B synthesis/advance/overlap/verify.py
python -B synthesis/advance/overlap/verify.py --inventory
~~~

The first command needs only Python's standard library. It verifies every distinct component shape outside the earlier binary and isolated-group class. The second also reconstructs the 1,094 parent groups and product IDs from the checkout using the existing analysis environment. The upstream bank reader loads structural fields and identifier columns. The proof and tests require no response labels. Both compare against [results.json](results.json). To write a fresh copy add the flag --out followed by a file path.

Uniform panel lists contain each equiprobable panel once. Above two reads and below full measurement, exact upper bounds use either static dual edge weights in lexicographic order and the reversal proposition or the finite test orbits embedded in verify.py. The latter are solutions found by a symmetry-reduced numerical optimization. The final independent check uses all tuple states without symmetry reduction and exact integer arithmetic. It also enumerates all 720 full orders in the six-product example. Product IDs are listed in digit order under the canonical labeling.

Static and sequential guarantees agree on every local cap in the reconstructed development inventory. This result leaves unrestricted overlapping groups open above three purchases. It does not bound the empirical performance of methods that know the initial ranking, learn a predictive distribution or combine local budgets before selecting products.

For numerical discovery, run `python -B synthesis/advance/overlap/search.py` from B_PAMPA. The solver averages strategies over group-preserving permutations and minimizes the root value of the rank recursion. The weight vector can vary with the LP solver among alternative optima. Only the saved rational witnesses are used for the exact bounds. The search is intended for small equal-price examples with up to six products.
