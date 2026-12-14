# Direct transductive contrast design

From B_PAMPA with the reference dependencies and assertions enabled, run

~~~sh
python -B synthesis/transductive/design.py --out runs/transductive_recheck
~~~

The script uses the adjacent reference study's Gaussian projection, free NH ranking, time-screened inputs and guarded reader. It imports the historical input loader through that study. This is an exploratory comparison on the same outcomes. No new prior or outcomes were fitted. The [supplementary note](transductive.tex) gives constraints, tie handling, results and limits.

The CLI writes plans before accessing the outcome file. In each team, G minimizes the largest within-group pair variance and V minimizes weighted mean within-group pair variance. The greedy comparator reduces V per paid product. The recommendation uses the same Gaussian update for all three. Enumeration optimizes over feasible direct panels only. These objectives do not minimize realized decision loss.

- plans.csv and cells.csv give selected slot IDs representing unique products, prices in product counts, variance objectives and outcomes.
- teams.csv, budgets.csv and summary.csv report equally weighted averages.
- checks.json records feasible counts, overlap and the largest discrepancy between two covariance methods. Runtime assertions also check all 64 greedy outcomes against the adjacent study, independent counts by a generating polynomial, purchased-only inference, objective dominance and panel identities.
