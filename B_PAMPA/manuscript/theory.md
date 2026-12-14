# Exact decision radius under fixed noiseless linear information

The proposed equality holds for a finite nonempty menu, a real Hilbert unit ball and an unrestricted randomized final recommendation. The adversary knows the rule and chooses the parameter before the recommendation is drawn. The loss takes an expectation over that draw. No distribution of the parameter is needed.

## Result and constructive proof

Let $v_1,\ldots,v_s$ be a fixed list of observed contrast vectors with $V=\operatorname{span}\{v_j\}$ and let $\phi_i$ denote the alternatives. The score of alternative $i$ is $\langle\theta,\phi_i\rangle$ for $\|\theta\|\le1$. The observed vector is $y_j=\langle\theta,v_j\rangle$. A kernel model is a special case of this representation. Put $z_i=(I-P_V)\phi_i$, let $c$ be the center of a smallest enclosing ball of the $z_i$, and denote its radius by $R$. Then

$$
\inf_{\delta}\sup_{\|\theta\|\le1}
\left[\max_i\langle\theta,\phi_i\rangle-
\sum_i\delta_i(y)\langle\theta,\phi_i\rangle\right]=R,
\qquad \delta(y)\in\Delta.
$$

All features and observations lie in a finite-dimensional span. Projecting any center onto the convex hull of the residuals cannot increase its maximum distance. Thus a smallest center exists in that hull, including for coincident or affinely dependent points.

**Conditional loss.** Consistent observations determine $a=P_V\theta$. For dependent reference vectors use the Moore–Penrose inverse of their Gram matrix. The feasible unobserved component $u$ ranges over the ball in $V^\perp$ of radius $\rho=\sqrt{1-\|a\|^2}$. Set $m_i=\langle a,\phi_i\rangle$ and $z_\pi=\sum_i\pi_i z_i$. For any recommendation distribution $\pi$ its conditional worst loss is

$$
L_y(\pi)=\max_i\{m_i-\pi^\top m+\rho\|z_i-z_\pi\|\}.
$$

The maximum over finitely many competitors commutes with the supremum over $u$. For each competitor with nonzero difference the vector $\rho(z_i-z_\pi)/\|z_i-z_\pi\|$ attains the corresponding supremum. At $y=0$, minimizing $L_0$ places $z_\pi$ at a smallest center, hence the minimax value is at least $R$.

**A rule for the upper bound.** If $R=0$ or $\rho=0$ choose a maximizer of $m_i$. Otherwise take any maximizer

$$
\pi\in\arg\max_{p\in\Delta}\left\{p^\top m-\frac{\rho}{2R}\|z_p-c\|^2\right\}.
$$

A Borel tie convention is the minimum-Euclidean-norm maximizer. It is the pointwise limit as $\varepsilon\downarrow0$ of the unique continuous maximizers obtained by subtracting $\varepsilon\|p\|^2$. For each $i$, the feasible direction $e_i-\pi$ gives

$$
m_i-\pi^\top m\le \frac{\rho}{R}\langle z_\pi-c,z_i-z_\pi\rangle .
$$

Writing $d_i=\|z_i-z_\pi\|$ and expanding the square gives

$$
m_i-\pi^\top m+\rho d_i
\le \rho R-\frac{\rho}{2R}
\left(\|z_\pi-c\|^2+(d_i-R)^2+R^2-\|z_i-c\|^2\right)
\le\rho R\le R.
$$

This proves the global optimum and supplies an implementable rule. At a particular nonzero observation the exact conditional minimax value may be smaller than $\rho R$. For example, a competitor that dominates all others over the feasible ball yields conditional regret zero.

**Equivalent minimax proof.** For fixed $y$, write the maximum in $L_y$ as a maximum of the weighted average of the same terms over $\lambda\in\Delta$. The resulting payoff is continuous, convex in $\pi$ and affine in $\lambda$. [Sion (1958), Theorem 3.4](https://msp.org/pjm/1958/8-1/pjm-v8-n1-p14-p.pdf) permits reversing the extrema. For fixed $\lambda$ the choice $\pi=\lambda$ bounds the inner minimum by
$\rho\sum_i\lambda_i\|z_i-z_\lambda\|\le \rho\sqrt{\sum_i\lambda_i\|z_i-z_\lambda\|^2}\le \rho R$.
The reversal applies after maximizing over residual vectors. Applying it directly to the original regret as a function of $\theta$ would lack the required concavity.

## Computation, joint menus and scope

With residual Gram matrix $G$ the radius admits the primal and dual forms

$$
R^2=\min_b\max_i\|z_i-b\|^2
=\max_{p\in\Delta}\{p^\top\operatorname{diag}G-p^\top Gp\}.
$$

For any $p$, the dual expression is its centered variance. The center $z_p$ supplies a primal upper bound via the largest squared distance. The active points of an optimal ball admit convex weights with barycenter $c$. This is the finite-dimensional case of [Lim and McCann (2022), Theorem 1(b)](https://www.math.toronto.edu/mccann/papers/LimMcCann20.pdf). Residualization uses $G=K_{QQ}-K_{QV}K_{VV}^\dagger K_{VQ}$, with $K_{VV}$ the reference contrast Gram matrix. A positive ridge generally changes the result.

For menus indexed by $j$ with fixed nonnegative weights $w_j$, a shared parameter and the same observed information, form all joint alternatives $\sum_j w_j\phi_{j,i_j}$. Maximizing the weighted sum over this Cartesian product gives exactly the weighted sum of menu optima. Joint randomization can be replaced by its marginals because expected loss is additive. The exact value is the radius of the **weighted Minkowski sum** of the residual sets. It is at most the weighted sum of the separate radii. For two equally weighted menus $\{\pm e_1\}$ and $\{\pm e_2\}$ in orthogonal directions with no observation, the joint value is $1/\sqrt 2$ and the mean of the marginal radii is 1. With parallel directions both are 1.

For a binary menu, the residual radius is $\|z_1-z_2\|/2$. If the recommendation must be deterministic, the zero-observation loss for that menu is twice this value. The equality for randomized recommendations therefore does not certify the regret of a specific deterministic ranking rule. The unit norm, exact observations, fixed reference information, and a common parameter in the joint claim are substantive assumptions. Empirical regret under a regularized decoder is a separate quantity. An all-reference calculation gives a lower bound for smaller fixed reference sets through orthogonal contraction as the span grows.

## Nearest theoretical precedents

The accompanying BibTeX file separates the elementary geometric ingredients from the decision problem.

- [Mastin, Jaillet and Chin (2015)](https://hdl.handle.net/1721.1/110966) give the randomized minmax-regret convention with an opponent who sees a distribution before its realization. [Chassein and Goerigk (2017)](https://doi.org/10.1016/j.ejor.2016.10.055) analyze combinatorial regret with ellipsoidal uncertainty.
- [Foucart and Liao (2024)](https://doi.org/10.1016/j.jco.2024.101841) study the radius of information for recovery under linear observations. Here the target is the utility gap of a decision. Its geometry acts on residual alternatives.
- [Yata (2021), Theorem 3](https://arxiv.org/abs/2111.04926) obtains half a zero-information modulus for a binary treatment choice under its own regularity and noise conditions. In the binary Hilbert model the modulus at zero for the score contrast is its residual norm.
- [Boutilier et al. (2006)](https://doi.org/10.1016/j.artint.2006.02.003) use minimax regret to guide utility elicitation. [Montiel Olea et al. (2024)](https://arxiv.org/abs/2408.09187) relate minimax regret to geometric selection of experimental sites under different restrictions.

The mathematical contribution to state narrowly is the exact fixed-information identity for a finite randomized menu, its constructive upper bound, and its joint-menu consequence. The variance duality, the randomized game convention and the binary half-modulus idea have precedents. The sources checked here do not establish priority for the combined identity.

## Numerical checks

From the B_PAMPA directory, run `python scripts/check_radius_theorem.py --out results/radius_theorem_replay`. The synthetic suite contains 15 single menus and 47 weighted pairs of menus with two to four alternatives per menu. It includes absent information, partial coverage, redundant observations, full coverage and a common unobserved offset that cancels in each comparison. The primal enumerates circumcenters in explicit Euclidean coordinates. An independent simplex calculation recovers the variance dual and checks the first-order conditions for the constructive rule. The implementation also reconstructs feasible adversarial parameters and recomputes each worst loss in the original coordinates.

Across 62 cases and 262 observation settings, including 200 nonzero observations, the largest primal–dual discrepancy in squared radii was 1.56 × 10⁻¹⁵ or less. The maximum excess over the conditional upper bound was below 2.65 × 10⁻¹⁶. The largest discrepancy against the kernel implementation was 4.80 × 10⁻⁸ or less in radius units. These checks test the computations under the mathematical assumptions.
