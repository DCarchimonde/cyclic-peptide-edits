# How much can a reference panel guarantee over uniform choice?

## Conditional improvement and the smallest compatible tie

Let the augmented parameter have norm at most $B$. Center action features at the mean of a uniform draw, writing $a_i=\phi_i-\bar\phi$. In a batch, an action is a whole tuple of choices and its feature is the weighted sum of the component features. All expectations are over the decision maker's randomization with the parameter fixed. Let $P$ project onto the span of the observed vectors, $u=P\theta$, $b=\|u\|$ and $\rho=(B^2-b^2)^{1/2}$. If $B<b$, the observations contradict the stated bound.

Write $h_i=\langle u,a_i\rangle$ and $K_{ij}=\langle(I-P)a_i,(I-P)a_j\rangle$. Let $p$ be a distribution over actions, $p_0$ uniform and $q=p-p_0$. The guaranteed improvement over uniform is exactly

$$
q^\top h-\rho\sqrt{q^\top Kq}.
$$

Indeed the unobserved component of the parameter is free to point against the residual recommendation vector. To maximize the guarantee, one can maximize $q^\top h-\rho t$ subject to $p$ belonging to the probability simplex and $\|K^{1/2}q\|\le t$.

A strictly positive guarantee exists precisely when $\rho<r_*$, where

$$
r_*^2 =
\begin{cases}
h^\top K^\dagger h & h\in\operatorname{range}K,\\
+\infty & \text{otherwise}.
\end{cases}
$$

The minimum residual norm that makes all actions tie is $r_*$. If this tie is feasible, every distribution has zero gain there. If $h$ lies in the range of $K$ and $\rho<r_*$, a sufficiently small positive step from $p_0$ along $K^\dagger h$ is feasible and strictly improves the guarantee. Otherwise step along the projection of $h$ on the null space of $K$. Both directions sum to zero. Equivalently $B_*=(b^2+r_*^2)^{1/2}$ is the sharp upper frontier on the assumed parameter bound admitting a strictly improved guarantee. It is a geometric threshold, without a sampling interpretation.

## The exact binary tradeoff

Normalize to $B=1$. Let $a=\phi_1-\phi_2$ have length $\tau>0$. For each admissible panel $J$, define $e_J=\|P_Ja\|/\tau$ and $d_J=\sqrt{1-e_J^2}$. Choose the panel maximizing $e_J$, and write $e,d$ for its fractions. Regret is the expected score forgone relative to the better option. Require $L(p,\theta)\le(1+\eta)L(p_0,\theta)$ at every parameter, where $0\le\eta\le1$. The optimal minimax value over deterministic adaptive purchase rules ending in an admissible panel and allowing randomized terminal recommendations is

$$
\frac{\tau}{2}\max\{d,(1-\eta)\psi(e)\},\qquad
\psi(e)=
\begin{cases}
1 & e^2\le 1/2,\\
2ed & e^2>1/2.
\end{cases}
$$

For a fixed panel, orient the gap toward the option with larger projected score. Its conditional interval is $[m-w,m+w]$, where $m=|\langle u,a\rangle|$ and $w=\rho\tau d$. If $m\ge w$, select that option. At $m=w=0$ either choice has zero loss. When $m<w$, the possible gap has both signs and the cap is equivalent to $|t|\le\eta$ for signed bias $t=2p_{\rm winner}-1$. The two worst endpoint losses are $(1-t)(w+m)/2$ and $(1+t)(w-m)/2$. Equalizing them and clipping gives $t=\min(\eta,m/w)$ and conditional optimum

$$
\frac{1}{2}\max\left\{w-\frac{m^2}{w},(1-\eta)(w+m)\right\}.
$$

The first term in braces is bounded by $\tau d$. Writing $x=\|u\|$ bounds the second by $(1-\eta)\tau$ times
$\min(ex,d\sqrt{1-x^2})+d\sqrt{1-x^2}$.
The maximum is $\psi(e)$, attained in this upper envelope at $x=\min(e,d)$. The two bounds hold for the same fixed panel.

For an adaptive lower bound, the all-zero observation path gives $\tau d/2$. For the other bound, the case $d=0$ is immediate. Simulate the rule at $\theta_0=c a/\tau$ with $0<c<\min(1,d/e)$, setting $d/e=+\infty$ at $e=0$. If the resulting path ends with fraction $f\le e$, every parameter with the same projection gives the same path by induction. The conditional gap divided by $\tau$ occupies

$$
cf^2\ \pm\ \sqrt{(1-f^2)(1-c^2 f^2)}.
$$

It contains both signs, so the cap permits bias at most $\eta$. The larger endpoint is $\cos(\arcsin f-\arcsin(cf))$, decreasing in $f$ because the angle difference increases. Substitution of $f=e$ and passage to the upper limit of $c$ therefore give $(1-\eta)\tau\psi(e)/2$. This proves the formula, including the discontinuity between strict ambiguity and a one-sided interval. For any $B>0$ the global risk scales by $B$.

The smallest slack preserving the unrestricted minimax value is $1-d/\psi(e)$ if $d>0$. It is zero if $d=0$. For strict protection, $\eta=0$, observing references cannot reduce worst-case regret unless more than half of the squared contrast is visible.

## Exact criterion for finite menus

Fix an observation span and an interior baseline distribution $p_0$. Recenter all action features at the baseline mean, writing $a_i=\phi_i-\sum_jp_{0j}\phi_j$ and $A=\operatorname{span}\{a_i\}$. We work with the unit ball and assume $r=\max_i\|a_i\|>0$. The baseline's worst loss is $r$, attained precisely at the finitely many parameters $\theta_i=a_i/r$ associated with farthest actions. For these indices set

$$
T_i=\min\{\|v\|^2:Pv=P\theta_i,\ v\perp A\},
$$

with value $+\infty$ for an empty feasible set. Among policies that never incur higher expected regret than this baseline, **strict improvement on its worst-case regret is possible if and only if every $T_i>1$**.

If $T_i\le1$, let $v$ realize the minimum. For each $0<t<1$, the observation at $t\theta_i$ coincides with that at $tv$, a tie strictly inside the ball. Let $w$ be the mean centered recommendation at that transcript. Both signs of each sufficiently small perturbation in $\ker P$ are compatible at $tv$. Safety and $\langle tv,w\rangle=0$ force $w\perp\ker P$. Consequently $\langle t\theta_i,w\rangle=0$. Loss $tr$ approaches $r$.

Conversely if every $T_i>1$, no worst-case transcript admits a tie. The conditional improvement result applies to any interior baseline by centering with $h_i=\langle u,a_i\rangle$ and using the minimum-norm tie argument. Equivalently, the compact convex set of possible centered scores excludes zero. A strictly separating vector can be made zero-sum by subtracting its coordinate sum times $p_0$, since all centered scores are orthogonal to $p_0$. A sufficiently small step in this direction from $p_0$ is feasible and strictly improves the baseline uniformly at that transcript. By continuity the same rule maintains a positive lower bound in a neighborhood. Use the first applicable rule in this finite cover of worst-case transcripts, and the baseline elsewhere. Within the union the minimum of the finitely many positive lower bounds reduces worst-case loss. Outside it compactness gives a strictly smaller maximum baseline loss. It suffices for compactness to project to the finite span of all observations and actions.

### Computing the tie energies

Let $C_A=\Pi_A P\Pi_A$ on $A$ have orthonormal eigenvectors $u_j$ and eigenvalues $s_j$. If $\theta_i=\sum_j c_{ij}u_j$, then

$$
T_i=\sum_{j:s_j<1}c_{ij}^2\frac{s_j}{1-s_j},
$$

with infinite energy if any nonzero coefficient lies in the unit eigenspace. Indeed the operator $P$ restricted to $A^\perp$ has left Gram operator $P(I-\Pi_A)P$ on the observation space. Its eigenvectors $Pu_j/\sqrt{s_j}$ for $s_j>0$ have eigenvalues $1-s_j$. The coordinate of the required observation in each of these directions is $c_{ij}\sqrt{s_j}$. The squared minimum norm is their inverse-Gram quadratic form. An independent calculation solves the joint linear system with zero centered scores and the same observed reference contrasts. The output file `uniform_vertices.csv` records option IDs and both energies for each farthest joint tuple and individual menu vertex.

## A sufficient impossibility condition for any number of actions

Let $A$ span all centered joint actions, $P$ project onto the entire eligible reference bank, $\gamma=\|P|_A\|^2$ and $r=\max_i\|a_i\|$. If $\gamma\le1/2$, every policy with pointwise regret at most uniform regret has worst-case regret at least $r$. Uniform choice attains $r$. This statement also covers randomized and sequential acquisition, since a decision maker observing the full bank can simulate all such rules. With $r=0$ the claim is immediate.

Take a longest centered action $a_*$ and $\theta=t a_*/r$ for $0<t<1$. Fix its full-bank transcript. Let $w\in A$ be the recommendation's mean centered feature over all random draws. Its worst compatible improvement over uniform is bounded above by

$$
\langle P\theta,Pw\rangle-\sqrt{1-\|P\theta\|^2}\|(I-P)w\|
\le\left[t\gamma-\sqrt{(1-t^2\gamma)(1-\gamma)}\right]\|w\|.
$$

The bracket is strictly negative when $\gamma\le1/2$ and $t<1$. Protection forces $w=0$. Its loss at this parameter is $tr$, which tends to $r$. This argument does not require every query to share one binary direction.

For the computational check let $H$ subtract the uniform mean in each menu separately. Put $M=H K_{QQ}H$ and $C=H D$, where $D$ contains query-to-reference differences in inner products. Then $\gamma$ is the largest eigenvalue of

$$
M^{\dagger/2}C(G+\lambda I)^\dagger C^\top M^{\dagger/2}
$$

on the positive eigenspace of $M$. The span of the weighted joint choices equals the span of the within-menu centered features whenever all menu weights are positive, since tuples differing in a single entry recover each menu's differences. Releasing all purchase and distinct-backbone constraints enlarges the possible observation span. A bound below one half for this enlarged bank covers every admissible selection.

## Archive calculation

The script reads the previously adjudicated reference eligibility and option graphs. The empirical cases all have squared canonical correlations strictly below one. The bounds involve only Gram matrices. Run from B_PAMPA after restoring the external-study inputs.

~~~sh
python scripts/uniform_geometry.py --out runs/uniform_geometry
~~~

| Query collection | Full bank, exact | Full bank, ridge 0.25 | Joint instances |
|---|---:|---:|---:|
| Leave one research team out | 7.7308% | 6.7101% | 8 |
| Calendar | 0.6174% | 0.5347% | 3 |
| Recovered Golosov | 1.4199% | 1.2658% | 1 |

Entries are the largest $\gamma$ across the indicated joint instances. The calendar instances reuse some of the same decisions. The full-bank impossibility bound concerns the stated model, expected decision loss and a pointwise comparator. An average observed improvement in archived data can coexist with this bound. For an alternative kernel, the projections require recomputation.

The output table records each individual menu and joint problem. The tie energy columns give the minimum squared parameter norm compatible with both a tie and the full-bank transcript generated by each longest centered action scaled to norm one. The two computations of tie energy agree within 1.4 × 10⁻¹⁶ over 170 farthest-vertex records, counting individual menus and joint actions at both ridge values. The script also checks the binary formula at 81 angles and seven cap values against the conditional endpoint envelope.

## Related decision criteria

Ghavamzadeh, Petrik and Chow studied [robust regret against a baseline in model-based decision problems](https://proceedings.neurips.cc/paper/2016/hash/9a3d458322d70046f63dfd8b0153ece4-Abstract.html). Ben-Michael, Greiner, Imai and Jiang [maximize worst-case improvement over a baseline](https://doi.org/10.1080/01621459.2025.2489135) in their equation 4. Their Proposition 1 gives the corresponding population guarantee when the model restrictions hold. Here the multiplicative cap constrains pointwise decision regret and the reference panel determines which parts of the parameter can be observed.
