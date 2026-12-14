# Pointwise regret protection when the score scale is unknown

## Decision and comparator

Let $x$ range over all nonzero elements of a real Hilbert space. The decision maker observes inner products with selected vectors, then recommends one of finitely many actions. The adversary fixes $x$ before any random choices. Every loss below averages over acquisition and recommendation randomness at that fixed $x$.

For action vectors $\phi_i$ and baseline probabilities $p^0_i$, put

$$
a_i=\phi_i-\sum_j p^0_j\phi_j,\qquad
C=\operatorname{conv}\{a_i\},\qquad A=\operatorname{span} C.
$$

The baseline need not be uniform in the finite-menu result. The centered recommendation vector is $w=\sum_i p_i a_i\in C$ and $0\in C$. Write $h_C(x)=\max_i\langle x,a_i\rangle$. The normalized regret and its baseline are

$$
L(p,x)=\frac{h_C(x)-\langle x,w\rangle}{\|x\|},
\qquad
L_0(x)=\frac{h_C(x)}{\|x\|}.
$$

We require $L(p,x)\le (1+\eta)L_0(x)$ for **every** nonzero $x$, with $\eta\ge0$. This requirement compares expected losses at each parameter. It gives no guarantee for an individual random draw. A weighted batch uses joint actions with additive scores, and any baseline with the intended marginals. The joint requirement concerns aggregate regret. To protect each menu separately impose the requirement on each marginal decision.

## Exact test on a finite menu

For a fixed panel let $P$ project onto its observation span $V$, let $R=I-P$, and write $u=Px$ for the observed projection. An admissible transcript has at least one nonzero completion. Each completion $u+r$, $r\in V^\perp$, leads to the same recommendation. This also holds for a given path of deterministic sequential purchases.

**Proposition.** The pointwise cap holds at every completion of a transcript if and only if there is $c\in\eta C$ such that

$$
R(w+c)=0,\qquad \langle u,w+c\rangle\ge0. \tag{1}
$$

These are linear constraints in the recommendation probabilities and auxiliary weights representing $c$. To impose them numerically one can write $c=\sum_i q_i a_i$ with $q_i\ge0$ and $\sum_i q_i=\eta$. When $\eta=0$, the test requires $w\in A\cap V$ and $\langle u,w\rangle\ge0$.

**Proof.** Multiplying by $\|x\|$ gives the equivalent condition

$$
\max_{c\in\eta C}\langle u+r,w+c\rangle\ge0
\quad\text{for every }r\in V^\perp.
$$

The zero completion, if present, satisfies this inequality automatically. A single $c$ satisfying (1) suffices. For necessity, form the compact convex set
$S=\{(R(w+c),\langle u,w+c\rangle):c\in\eta C\}$. If (1) fails, $S$ misses the closed ray $\{(0,t):t\ge0\}$. Strict separation gives $z\in V^\perp$ and $\alpha\ge0$ for which

$$
\max_{c\in\eta C}\big\{\langle z,w+c\rangle+
\alpha\langle u,w+c\rangle\big\}<0.
$$

For $\alpha>0$ take $r=z/\alpha$. For $\alpha=0$ take $r$ a sufficiently large positive multiple of $z$, using compactness to bound the second term. Either completion violates the cap. All relevant subspaces may be restricted to the finite span of the actions and observation vectors.

### Exact minimax risk under zero slack

For a fixed panel put $D=C\cap V$. At $\eta=0$ choose a maximizer of $\langle u,w\rangle$ over $w\in D$ and implement it by mixing actions. This rule is protected since $0\in D$. By (1) every protected recommendation belongs to $D$, and every element of $D$ has the same score at every completion of $u$. Consequently the rule attains the best protected expected score simultaneously at every parameter. Its minimax risk is the directed Hausdorff distance from $C$ to $D$,

$$
\sup_{x\ne0}\frac{h_C(x)-h_D(x)}{\|x\|}
=\max_i \operatorname{dist}(a_i,D).
$$

Indeed, if $z_i$ is the nearest point of $D$ to $a_i$, then $\langle x,a_i\rangle-h_D(x)\le\|x\|\|a_i-z_i\|$. For a nonzero maximizing residual take $x=a_i-z_i$. The projection inequality gives $h_D(x)=\langle x,z_i\rangle$ and attains the bound. If all residuals vanish the risk is zero.

The baseline worst case is $r=\max_i\|a_i\|$. Since $0\in D$, improvement is strict exactly when $h_D(a_i)>0$ for every $i$ with $\|a_i\|=r$. Indeed the nearest point to $a_i$ is zero exactly when $h_D(a_i)=0$. If the baseline assigns every action positive probability, $C$ contains a relative neighborhood of zero in $A$. Then the strict improvement test reduces to requiring a nonzero projection onto $A\cap V$ for each farthest action.

### Consequences

If $A\cap V=\{0\}$, (1) reduces to $-w\in\eta C$. In particular, exact protection forces $w=0$ at every transcript. Probabilities need not coincide with those of the baseline when the features are affinely dependent, but their expected scores coincide for every $x$. For affinely independent action vectors the condition becomes $p_i\le(1+\eta)p_i^0$ for all $i$. Indeed $w+c=0$ then makes $p+q=(1+\eta)p^0$ by uniqueness of affine coordinates. These coordinatewise inequalities always suffice, even when the vectors are dependent, because the losses of the individual actions are nonnegative.

A randomized sequential policy can be simulated given the full bank of observations. Average its terminal distribution over the simulated random draws. Test (1) on this averaged distribution using the full observation span. This is exact for a given policy. It does not imply that every full-bank rule can be implemented with fewer purchases. The cap applies to the averaged recommendation and can permit individual branches that violate the cap in isolation.

In the augmented error model $v_j=(v^{(0)}_j,\sqrt{\lambda}e_j)$ with $\lambda>0$ and orthonormal error directions, all action vectors have zero error coordinates. No nonzero linear combination of reference vectors has zero error coordinates. Thus $A\cap V_{\rm full}=\{0\}$. Exact protection then forces the baseline expected score, even with a randomized choice of observations and unlimited access to that bank. This uses unbounded compatible residuals at a fixed transcript. A known bound on $\|x\|$ changes the conclusion.

## A binary target with deterministic sequential purchases

Take a uniform baseline and divide the normalized regret by the positive norm of the target contrast. Write $a$ for the resulting unit contrast, $d_J=\|(I-P_J)a\|$ and $d_*=\min_J d_J$ over all feasible terminal panels. Assume any feasible panel may be acquired in a fixed order. Use $0\le\eta\le1$ because any binary rule meets the cap for $\eta\ge1$.

**Theorem.** The minimax value with deterministic sequential acquisition and a randomized recommendation is

$$
\begin{cases}
0, & d_*=0,\\[2pt]
\displaystyle\max\left\{\frac{d_*}{1+d_*},\frac{1-\eta}{2}\right\}, & d_*>0.
\end{cases} \tag{2}
$$

**Proof.** When $d_*=0$, a fixed panel determines the gap exactly. For $d_*>0$, every terminal transcript admits positive and negative gaps by varying the residual along $(I-P_J)a$. Thus the probability of either action cannot exceed $(1+\eta)/2$. At $x=a$ this gives loss at least $(1-\eta)/2$. For the other lower bound follow the policy's transcript at $x=a$ through its final set $J$. Every nonzero $x_t=a-t(I-P_J)a$ has this same transcript by induction. If action one has probability $p$ there, the losses at $t=0$ and in the limit $t\to\infty$ are $1-p$ and $p d_J$. Their maximum is at least $d_J/(1+d_J)$.

For attainment select a fixed minimizing panel. Follow the sign of the projected gap with probability $\min\{1/(1+d_*),(1+\eta)/2\}$ and split ties equally. A correct sign costs at most one minus that probability in normalized units. When the sign is wrong, the normalized gap is bounded by $d_*$, so the loss is at most $d_* /(1+d_*)$. A tie costs at most $d_*/2$. The cap holds at each parameter.

For $d_*>0$ the smallest slack preserving the unrestricted value is $(1-d_*)/(1+d_*)$. At $d_*=0$ it is zero. In particular, $d_*>0$ can coexist with $d_{\rm full}=0$ when feasibility prevents purchasing all references.

## A binary target with one randomized purchase

Let the reference Gram $G$ be positive definite and let $h_j=\langle v_j,a\rangle$. Use the same signed representation as in the one-purchase linear program. The first action is recommended with probability

$$
\frac12\left(1+\sum_j b_j\,\operatorname{sign}\langle v_j,x\rangle\right),
\qquad \|b\|_1\le1.
$$

For worst-case optimization under the cap it still suffices to use signed rules. The pointwise inequality is preserved by reflection with an action swap, positive rescaling of the parameter, mixtures of these policies and pointwise limits of their decision probabilities. Hence the reflection and logarithmic averaging argument of the scale-free analysis applies to the constrained problem as well.

### When the full bank leaves a residual

If $d_{\rm full}=\|(I-P_{\rm full})a\|>0$, every strict sign vector of reference outcomes is compatible with either target sign. Positive definiteness gives a parameter realizing any specified vector of reference outcomes. Changing the unrestricted residual along $(I-P_{\rm full})a$ reverses the target without changing those observations. Therefore the necessary and sufficient cap on signed rules is

$$
\|b\|_1\le\eta. \tag{3}
$$

Indeed the worst absolute signed bias over the sign cube is $\|b\|_1$. The worst pointwise regret factor for this policy is exactly $1+\|b\|_1$. A zero target gap incurs zero loss under both rules. Equation (3) replaces the mass bound of the ordinary one-purchase linear program. In the weighted dual lower bound, the penalty for the maximum coordinate excess is multiplied by $\eta$.

**The entire protection curve.** Let $F(\eta)$ be the optimal risk under (3). Suppose $L$ is a lower bound on $F(1)$, and a signed policy of mass $B>0$ has risk at most $U\le 1/2$. Then for every $0\le\eta\le1$,

$$
\max\{L,(1-\eta)/2\}
\ \le\ F(\eta)\ \le\
\tfrac12-\min\{\eta/B,1\}(\tfrac12-U).
\tag{4}
$$

The lower bounds use the unconstrained problem and the parameter $x=a$. For the upper bound mix the given policy with a uniform guess to meet (3). When $\eta\le B$ the difference between the upper bound and $(1-\eta)/2$ is $(\eta/B)[U-(1-B)/2]$. When $\eta\ge B$ the difference between the upper bound and $L$ is $U-L$. Thus one policy and its dual witness control the entire curve.

In particular, $F(\eta)=\max\{F(1),(1-\eta)/2\}$ for all $\eta$ if and only if an unconstrained optimal signed rule has mass $1-2F(1)$. Sufficiency follows by mixing that rule with a uniform guess. Necessity follows by taking an optimal rule at $\eta=1-2F(1)$, since its loss at $x=a$ forces at least this much mass. An optimizer exists by compactness of the signed linear program's feasible weight set. If $F(1)=1/2$, a uniform guess already attains the optimum for every slack.

### When the full bank determines the target

If $d_{\rm full}=0$, write $a=\sum_j c_jv_j$ with $c=G^{-1}h$, and put $I=\{j:c_j\ne0\}$. A strict reference sign vector $s$ admits a positive target gap exactly when $c_j s_j>0$ for at least one $j\in I$. Magnitudes are arbitrary and the favorable term can dominate the others. For positive gaps the cap requires $s^\top b\ge-\eta$, and reflection handles negative gaps. It suffices to consider strict signs since a zero observation can be perturbed both ways without reversing a nonzero target gap. Averaging over such perturbations gives the actual zero-tie rule.

The necessary and sufficient inequalities, in addition to $\|b\|_1\le1$, are

$$
\operatorname{sign}(c_j)b_j-\sum_{k\ne j}|b_k|\ge-\eta
\qquad (j\in I). \tag{5}
$$

To see this, fix one favorable coordinate $s_j=\operatorname{sign}(c_j)$ and minimize $s^\top b$ over all remaining signs. These inequalities are linear after the usual positive and negative splitting.

Under exact protection, $\eta=0$, the resulting minimax values admit a simple classification.

- One nonzero coefficient means a single reference determines the target, giving zero loss.
- Two nonzero coefficients force equal signed magnitudes aligned with their corresponding coefficients and zero mass elsewhere. The optimum chooses either of these two references with probability one half and follows its aligned sign. Put $\rho_j=\operatorname{sign}(c_j)\langle v_j,a\rangle/\|v_j\|$ and $D_j=\sqrt{1-\max(0,\rho_j)^2}$. The value is $\max_{j\in I}D_j/2$. A positive target needs one positive aligned sign. Opposing aligned signs cause an even split and zero observations are averaged. On the half-space of a wrong or tied sign at $j$, the supremum normalized positive gap is $D_j$ by projection onto that half-space. If $\rho_j>0$ this is $d_{\{j\}}$ and the boundary can be approached by strictly wrong signs. If $\rho_j\le0$ the gap reaches one or approaches it at $a$. The other aligned sign must be correct. Thus every admissible signed rule attains this lower bound in the limit, and the equal mixture achieves it. For example $a=(1,0)$, $v_1=(-1,1)$, $v_2=(2,-1)$ has $c=(1,1)$ and $D_1=1$ despite $d_{\{1\}}<1$.
- Three or more nonzero coefficients force $b=0$, giving minimax value $1/2$. In fact (5) at zero slack requires $2|b_j|\ge\|b\|_1$ for every $j\in I$. Summing over $I$ precludes positive total mass. The reduction to signed rules establishes the minimax value without requiring that all pointwise-safe policies are literally identical.

These cases depend on the full span and the acquisition budget separately. In particular, for two active coefficients a randomized purchase can improve the strictly protected minimax value even though each separate deterministic purchase leaves the contrast unresolved.

## Magnitude in the archive

All ten calendar instances use the augmented model with $\lambda=.25$, so each has $d_{\rm full}>0$. In the saved signed designs the largest $\ell_1$ mass is approximately 0.001291225. For these returned policies the increase in pointwise expected loss over uniform choice is bounded by 0.12913% of the uniform loss. The statement compares expected losses at the same fixed parameter. It does not make the decision improvement positive for every parameter.

The two extreme rows of the one-purchase linear program give a further check. Any signed rule of worst-case risk at most $t$ with $d_{\rm full}>0$ satisfies

$$
1-2t\ \le\ \|b\|_1\ \le\ \frac{2t}{d_{\rm full}}-1.
$$

The lower bound follows at $x=a$. The upper bound uses the full-bank residual with perturbations in the most adverse signs. Substituting the archived primal upper bounds gives an upper limit below 0.001389 on the mass of any equally good or better signed solution across the ten calendar instances. The small absolute gains over uniform correspond to weakly biased recommendations even at the minimax optimum.

For the same ten instances, inserting the archived values of $L$, $U$ and $B$ (one minus the reported uniform mass) in (4) gives a numerical interval of width below $1.297\times10^{-7}$ throughout $0\le\eta\le1$. This uses the maximum of $U-L$ and $U-(1-B)/2$ in each instance and inherits the floating-point accuracy of the archived bounds.
