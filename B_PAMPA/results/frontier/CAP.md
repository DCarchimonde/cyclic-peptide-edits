# How much departure from a fair coin is necessary?

Use the same scale-free binary regret, unit contrast $a$ and one purchase. Require the rule's normalized expected regret at each $x$ to be at most $1+\eta$ times that of a uniform decision, $0\le\eta\le1$. The expectation includes the reference draw. The baseline at $x$ is $|\langle a,x\rangle|/(2\|x\|)$.

## Pointwise bound

The sign symmetrization and scale averaging used for the original one-reference problem preserve this inequality at every $x$. With positive ridge, $a$ lies outside the span of all observation vectors. Holding the entire vector of measurements fixed, one can shift $x$ along the orthogonal residual to realize either target sign. Thus the unconditional probability of either action must lie in $[(1-\eta)/2,(1+\eta)/2]$ at each measurement vector. All measurement sign vectors are realizable because the observation Gram is positive definite. For a signed policy $b$ this is exactly $\|b\|_1\le\eta$. Necessity follows from the sign vector matching $b$ and sufficiency from the triangle inequality. Ties use equal probabilities.

With deterministic acquisition write $d_*$ for the minimum residual norm. The optimal risk under the cap is
$$
D(\eta)=\max\{(1-\eta)/2,\ d_* /(1+d_*)\}.
$$
The first term follows by taking $x=a$ and the second is the unrestricted deterministic lower bound. Measure a minimizing panel and follow the observed sign with probability $\min\{(1+\eta)/2,1/(1+d_*)\}$. Substitution into the two interval endpoints attains the bound. This also proves the claim for deterministic sequential acquisition with randomized terminal decisions.

## Exact randomized frontier

For each sign vector $s$, let $r_s$ equal half the norm of the projection of $a$ onto the closed cone of parameters having those observation signs. Using the polar cone, this is half the residual norm from nonnegative least squares with columns $-s_jv_j$ and response $a$. The constrained minimax value is
$$
V(\eta)=\min_{\|b\|_1\le\eta}\max_s r_s(1-s^\top b)
=\max_{w\in\Delta}\left[\sum_s w_sr_s-\eta\left\|\sum_s w_s r_s s\right\|_\infty\right].
$$
The second equality is finite-dimensional minimax for a bilinear payoff. Each adversarial distribution gives a lower line. Every slope lies in $[-1/2,0]$. Hence $V$ is convex, nonincreasing and piecewise linear. The greatest excess over $\max\{(1-\eta)/2,V(1)\}$ occurs at $\eta_0=1-2V(1)$, since the excess increases weakly up to that intersection and decreases weakly thereafter. The two-piece formula holds everywhere exactly when an unrestricted optimal policy has norm $\eta_0$. Necessity follows at the intersection. Sufficiency follows by mixing that optimizer with a fair coin.

We solve at $\eta_0$ and retain its dual line if the excess is positive. We then solve directly at the endpoints and the breakpoints of the maximum of the lower lines. Between any two consecutive breakpoints the lower bound is affine, and a mixture of the endpoint primal policies gives an affine upper bound. Their largest gap on the interval occurs at an endpoint. This certifies the full curve to numerical precision when all breakpoint gaps are small. More lines can be added if necessary.

The least cap to achieve risk at most $T$ is the minimum of $\|b\|_1$ subject to all sign rows having risk at most $T$. For nonnegative multipliers $w_s$ with $\|\sum_s w_s r_s s\|_\infty\le1$, the sum $\sum_s w_s(r_s-T)$ lower bounds that minimum. The script brackets the minimum at $T=V(1)+10^{-12}$ by propagating both unrestricted risk bounds. All checks use floating point.

## Reproduction

From the study directory, run

```sh
python scripts/capped_reference.py --out results/capped_reference
```

The script imports the original calendar construction and compares against the original active-face solver. It independently reconstructs all sign cones from the joint Gram matrix. The output files contain the per-instance frontier coefficients and cap bounds (`caps.csv`), the direct primal and dual checks (`curve.csv`), the near-optimal signed policies in the original reference slot order (`least_cap_design.csv`), and the adversarial distributions supporting the extra lines (`extra_line_dual.csv`). Relative risk savings are fractions. The cap saved relative to one is a reduction in allowable departure from uniform, with the number of purchases held fixed.

## Calendar results

Across ten calendar instances with four distinct menus, the calculation covers 54,272 sign cones. The minimum $\eta$ retaining unrestricted risk to within $10^{-12}$ ranges from $1.14860\times10^{-5}$ to $1.29122\times10^{-3}$. Thus $\eta=0.0013$ suffices throughout. The unrestricted relative reduction from the best fixed measurement is 0.000705% to 0.071174%. These are small model-based regret improvements. The calculations use no assay responses.

Eight instances have the two-piece frontier to numerical precision. Both exceptions occur with the 2020 reference bank. Each has the three-piece form

$$
V(\eta)=\max\{(1-\eta)/2,\ H(1-\eta/3),\ V(1)\}.
$$

For the three supporting orthants in each case, $H=3/\sum_s (1/r_s)$ is the harmonic mean of their half-radii. Give them masses $H/(3r_s)$. Each column contains both signs and hence has signed sum $\pm1$ over the triple. The resulting dual intercept is $H$ and the slope is $-H/3$. The upper bound at both intersections follows from solving for the endpoint policies as above.

| Source and menu prefix | $H$ | First break | Second break | Maximum excess over two pieces |
|---|---:|---:|---:|---:|
| Thorpe m_efd576 | 0.499980436471 | 0.00005868943895 | 0.00005907831487 | $4.321\times10^{-8}$ |
| Golosov m_11e652 | 0.499569406978 | 0.0012912230734 | 0.0012912246030 | $1.699\times10^{-10}$ |

The largest observed discrepancy between the endpoint primal and the proposed lower envelope is below $4\times10^{-16}$. This measures numerical agreement for the computed cone radii. A coarse grid alone would miss both short middle segments.
