# Can monotone shrinkage beat uniform choice at all three cutoffs?

**Yes, in hindsight.** For the archived leading order and fingerprint decoder, we maximized the smallest reduction in mean regret across 2020, 2021 and 2023. Outcomes from all three cutoffs entered the optimization. The results bound what this rule class could have achieved on those same decisions. They provide no estimate of performance on new data.

The original hard decisions had losses 0.30140625, 0.274375 and 0.2253125. Uniform choice had losses 0.223125, 0.19625 and 0.19625. The table shows reductions from uniform, in log units, for one maximizing rule per class.

| Global score or class | 2020 gain | 2021 gain | 2023 gain | Smallest gain | Best single step, smallest gain |
|---|---:|---:|---:|---:|---:|
| Absolute margin | 0.002890625 | 0.000625 | 0.010000 | 0.000625 | 0.000625 |
| Projected energy fraction | 0.014296875 | 0.001250 | 0.0109375 | 0.001250 | 0.001250 |
| Conditional minimax bias | 0.016715956 | 0.016715956 | 0.016875233 | 0.016715956 | 0.008750 |
| Convex hull of all three | 0.016715956 | 0.016715956 | 0.016875233 | 0.016715956 | 0.008750 |

## Decision class

Each score $s$ feeds a single nondecreasing function $f$ taking values in $[0,1]$ with $f(0)=0$. Follow the archived hard recommendation with probability $f(s)$ and choose uniformly otherwise. The probability of choosing a strict predicted winner is $(1+f(s))/2$. The original tie convention, absolute margin at most $10^{-7}$, always gives a fair split. The function has no year, target, menu or budget inputs.

Let $m$ be the predicted contrast, $a$ the query feature difference, $P$ projection onto the chosen reference span in the ridge-augmented model with $\lambda=0.25$, $v=\|(I-P)a\|^2$ and $b^2$ the squared norm of the minimum interpolant. The three scalar scores are

1. The absolute margin $|m|$.
2. The projected energy fraction $\|Pa\|^2/\|a\|^2$.
3. The absolute difference between the two conditional scale-free minimax probabilities, $\bigl(|m|/(\sqrt{m^2+vb^2}+\sqrt{vb^2})\bigr)^2$, with zero at a tie.

The third class allows a new monotone transformation of the minimax bias. Setting $f(s)=s$ would recover the original conditional probability on strict decisions. The oracle can select a much steeper function. The fourth class allows a global convex combination of the three classes.

## Finite optimization and exact certificate

There are 80 menu-by-budget-by-cutoff decisions. The single tied decision gives zero improvement for every rule and drops out. For each score the other 79 decisions take 55 distinct values. On this support, every admissible function is a convex mixture of threshold steps and the all-uniform rule. To see this, put mass equal to each increment in $f$ at the corresponding threshold and put the remaining mass on the zero function. We place thresholds halfway between adjacent scores, beginning with zero. Combining all three families yields 165 labeled steps plus uniform.

For row $i$, write $w_i$ for its original weight, $\Delta_i$ for its observed gap and $h_i$ for the hard hit score. Within a cutoff, each team receives equal weight, divided equally across sources, backbones, menus and finally the eight prefixes. A pure step $j$ has gain in year $y$

$$
G_{jy}=\sum_{i\in y} w_i\Delta_i (h_i-1/2)\,\mathbf{1}\{s_{ij}\ge t_j\}.
$$

Uniform contributes a row of zeros. For a probability vector $p$ on the rows and a probability vector $q$ on the three years, the primal and dual values are

$$
\max_{p}\min_{y}(G^\top p)_y=\min_{q}\max_{j}(Gq)_j.
$$

The absolute margin and projection optima use single thresholds 0.000397384762710 and 0.0001048713466505 respectively. In each case placing all dual mass on 2021 certifies the optimum. The exact values are $1/1600$ and $1/800$.

For the bias class and the full convex hull, the same two steps suffice. The exact gain vectors make the certificate directly checkable.

| Bias threshold | Mass | 2020 | 2021 | 2023 |
|---|---:|---:|---:|---:|
| 0.0000019696007 | 342/671 | 7/2560 | 91/3200 | 23/800 |
| 0.0000238146482 | 329/671 | 1/32 | 29/6400 | 29/6400 |

This mixture attains $14357/858880$ in 2020 and 2021 and $72469/4294400$ in 2023. Weighting the years by $q=(306/671,365/671,0)$ makes every step's gain at most $14357/858880$. Thus no global mixture within the stated classes can improve the worst cutoff further. The zero dual weight on 2023 follows from its slack in this solution. All three years entered the optimization.

## Reproduction

Run from B_PAMPA with assertions enabled.

~~~sh
python scripts/shrinkage_oracle.py --out runs/oracle
python scripts/shrinkage_oracle.py --check-raw --out runs/oracle_checked
~~~

The first command uses SciPy and four archived tables. The calendar panels and estimates give the hierarchy and original baseline checks. The frontier calendar margins and transfer probabilities supply the scalar scores. The solver proposes primal and dual weights. The script converts them to fractions and verifies both simplex constraints and equality of the lower and upper certificates with exact rational arithmetic on the archived decimal losses.

The optional second command requires the pinned external-study files and dependencies. It reconstructs the scores using independent kernel calculations and direct linear solves. All 165 nonuniform threshold partitions agree. Repeated score values correspond to the same query and the same unordered reference set. Repeated prefixes and reused Thorpe decisions do not provide independent replications.

The output files are summary.csv for the optima and dual weights, mixture.csv for nonzero primal weights and steps.csv for every labeled threshold's exact gain vector. The uniform row denotes the zero function regardless of the numeric placeholder in its threshold field.
