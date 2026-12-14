# Adaptive protection under one rule for all rankings

The accompanying supplement in [theory.tex](theory.tex) derives an exact rank-based minimax problem for a sequential acquisition rule independent of the initial ranking. Random stopping and overlapping groups are allowed. The comparison is the certified gain under full measurement of each group. The result uses unrestricted scores and fixed finite interval widths. The policy may use the ranking to update recommendations once purchases are finished.

The cost-ratio upper bound is attainable precisely when an equal-marginal lottery over whole components exists. The static optimum is also the sequential optimum for arbitrary binary overlap combined with disjoint larger groups priced uniformly within each group, and for any system permitting at most two purchases. This covers all 64 combinations of team and budget in the time-screened peptide inventory. In 50 cases every product fits. The remaining cases require a two-purchase argument (5) or the mixed group result (9).

## Replay

Run from this directory within B_PAMPA. Python 3.9 or later suffices for the exact certificate check. Run with assertions enabled.

~~~sh
python verify.py --out ../../runs/adaptive_bounds
python rank_lp.py
~~~

- [verify.py](verify.py) matches archived incidence systems to the corrected input by product relabeling, checks rational primal and dual witnesses, and prices every maximum-cardinality panel. It then enumerates all four-purchase rank trees with five products and a smaller variable-stopping example. Expected files are [adaptive_bounds.csv](adaptive_bounds.csv) and [checks.json](checks.json). These calculations use structure and cost only.
- [rank_lp.py](rank_lp.py) computes small general rank-flow LPs and static LPs with SciPy and NumPy. The numerical optima for Lee and Barlow at caps four and two respectively agree with the exact certificates. Tiny test instances exercise the constraints. The implementation enumerates orders and is unsuitable for unrestricted large inventories.
- Include [theory.tex](theory.tex) in a LaTeX article with amsmath, amssymb and booktabs.

Comparison-based reductions have precedents, including [Correa et al.](https://doi.org/10.1287/mnsc.2021.01580). The proofs here concern the specific donor-and-winner coverage test for certified partial measurement. No claim of bibliographic priority is made. The guarantees differ from a forecast-dependent comparison of observed average losses. No additional experimental records have been introduced.
