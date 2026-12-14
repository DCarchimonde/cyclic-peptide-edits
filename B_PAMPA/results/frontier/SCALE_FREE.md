# How much can one randomized reference resolve?

This calculation uses the original fingerprint kernel and the same three calendar pools. Each problem asks about one binary menu with one available purchase. Unlike a shared panel for many queries, each menu can choose its own design. The payoffs here are worst-case normalized regrets. All reference and target response values are excluded from the optimization.

## Loss, information and unknown scale

All rules are measurable. The unknown parameter is any nonzero vector $x$ in a real Hilbert space. In the augmented model of Section 12 of the original reference study take $x=(\theta,\epsilon/\sqrt{\lambda})$, observation vectors $v_j=(v_j^{(0)},\sqrt{\lambda} e_j)$ and options with zero error coordinates. We divide regret by $\|x\|$ and, for binary choices, by the norm of the target contrast. This changes the decision criterion from worst-case absolute loss on one known ball. The adversary fixes $x$ before the policy draws any random numbers. Expected loss averages over the entire policy at this fixed $x$.

For a measured subset $J$, the observations determine $u=P_J x$, where $P_J$ is orthogonal projection onto the span of $v_j$ for $j$ in $J$. For alternatives $\phi_i$, write $z_i=(I-P_J)\phi_i$ and $s_i=\langle u/\|u\|,\phi_i\rangle$, with $s_i=0$ at $u=0$. A terminal distribution $p$ has barycentre $z_p=\sum_i p_i z_i$. The exact conditional minimax problem on a finite menu is

$$
\min_{p\in\Delta}\max_i
\sqrt{\|z_i-z_p\|^2+[(s_i-p^\top s)_+]^2}.
$$

This is a second-order cone program. For $u\ne 0$, write $x=u+w$ and $\alpha=\|u\|/\|x\|$. When the residual space has positive dimension, the support against competitor $i$ is the supremum of $\alpha(s_i-p^\top s)+\sqrt{1-\alpha^2}\|z_i-z_p\|$ for $0<\alpha\le 1$, attained in the residual direction or approached as $\alpha$ tends to zero. Maximizing over $i$ yields the display. At $u=0$ only residual directions remain. If the observation span is the entire space, only the observed term remains. Its maximum over competitors is nonnegative, so the displayed expression still holds for each distribution.

## Binary choice with deterministic sequential measurements

Let $a$ be the unit contrast between two alternatives. Put $d=\|(I-P_J)a\|$, $q=|\langle a,u\rangle|/\|u\|$ when $u\ne0$ and zero otherwise, and $A=\sqrt{q^2+d^2}$. Assigning probability $p$ to the observed winner gives loss $\max\{(1-p)A,pd\}$. The conditional optimum uses $p=A/(A+d)$ with loss $Ad/(A+d)$. Split ties evenly, including $A=d=0$. The binary interval equalization step is standard in randomized minimax regret (Cui, 2021, [Section 5.3](https://doi.org/10.1162/99608f92.d07b8d16)). Here the interval endpoints follow from scale-free projection.

The fixed-panel worst case is $d/(1+d)$, since $A\le1$ and $x=a$ gives $A=1$. This value is also attained by following the observed sign with probability $1/(1+d)$ and splitting ties uniformly. Let $d_*$ be the minimum residual norm over feasible terminal sets at a fixed budget. The best deterministic sequential acquisition, allowing randomization in the final choice, has risk $d_* /(1+d_*)$. To see the lower bound, follow its path at $x=a$ to a terminal set $J$ and let $p$ be its probability of the first action on this path. Every nonzero $x_t=a-t(I-P_J)a$ gives the same observations at every step, by induction. The loss at $t=0$ is $1-p$. As $t$ tends to infinity the loss tends to $pd$ whenever $d>0$. Their maximum is at least $d/(1+d)$, which is at least $d_* /(1+d_*)$. A minimizing fixed panel attains the bound. The lower bound at $d=0$ is zero.

## Exactly one randomly selected reference

Suppose the $n$ possible observations have positive definite Gram $G$. The augmented model ensures this for $\lambda>0$. We can restrict attention without loss to signed decision weights $b$ with $\|b\|_1\le 1$. Choose $j$ with probability $|b_j|$, use the sign of $b_j\langle v_j,x\rangle$, and split zero ties. Any remaining probability selects an arbitrary reference and guesses uniformly. Equivalently the probability of the first action is

$$
\frac12\left(1+\sum_j b_j\,\operatorname{sign}\langle v_j,x\rangle\right).
$$

**Reduction to signs.** Reflect a policy by negating its observation and swapping its two actions. Mixing the policy and its reflection equally cannot increase worst-case loss. Its conditional signed biases $f_j$ are now odd, bounded by one, and zero at zero. Average the rule over scalings $x\mapsto e^t x$ with $t$ uniform on $[-L,L]$. The normalized loss of this averaged rule is bounded by the original supremum. Choose a subsequence along which the $n$ averages of $f_j(e^t)$ converge. For each fixed positive observation $y$, replacing 1 by $y$ shifts that interval by $\log y$. The change of the average vanishes, so along the same subsequence the limits depend only on signs. Pointwise passage preserves the risk bound for every fixed $x$. Multiplying each limiting bias by its selection probability gives the claimed $b$.

**Finite linear program.** For each subset $T$ let $r_T=(I-P_T)a$, $d_T=\|r_T\|$ and $s_{Tj}=\operatorname{sign}\langle v_j,r_T\rangle$. The empty subset is included. Minimize $t$ over $\|b\|_1\le1$, subject to

$$
\frac{d_T}{2}\left(1-s_T^\top b+\sum_{j:s_{Tj}=0}|b_j|\right)\le t
\qquad\text{for every }T.
$$

Split each $b_j$ into positive and negative parts for an ordinary linear program. With $h_j=\langle v_j,a\rangle$,
$d_T^2=1-h_T^\top G_{TT}^{-1}h_T$ and $s_T=\operatorname{sign}(h-G_{:T}G_{TT}^{-1}h_T)$.

**Proof.** By reflection take $\langle a,x\rangle>0$. In a fixed open sign cone the error probability is constant. The largest positive normalized contrast over its closure is the norm of the projection of $a$ onto that closed cone. At a nonzero projection the active equalities have some index set $T$. The residual from the cone projection lies in the span of its active normals, so the projected point equals $r_T$. Its nonzero signs agree with the cone. For its zero observations the displayed constraint charges the most adverse signs. This bounds every cone from above. Conversely, near any $r_T\ne0$ we can perturb all zero signs simultaneously in their most adverse directions because $G$ is positive definite. These perturbations preserve the other signs and the normalized contrast tends to $d_T$. Thus every row is necessary as an upper bound on worst risk. Actual zero ties are averages of their limiting sign choices. Rows with $d_T=0$ impose no additional restriction.

**Dual check.** Let $w_T$ be nonnegative masses summing to one on an arbitrary collection of these rows. Define $D=\sum_T w_T d_T$, $c=\sum_T w_T d_T s_T$ and $e_j=\sum_{T:s_{Tj}=0}w_Td_T$. The worst-case value is at least

$$
\frac12\left[D-\max_j (|c_j|-e_j)_+\right].
$$

Minimizing the weighted sum of rows over the unit 1-ball gives this expression. The code retains dual masses, recomputes projections on the marked zero coordinates, and compares the lower bound with an exhaustive upper bound. These are floating-point checks. For the upper bound, absolute inner products divided by the corresponding reference norm below $10^{-11}$ are treated as ties and charged the adverse sign.

## A strict gain from randomizing the measurement

Set $a=(1,0)$ and $v_{\pm}=(\sqrt{1-d^2},\pm d)$ for $0<d<1$. Each fixed observation has optimal risk $d/(1+d)$. Choose one uniformly and use its sign. For $\langle a,x\rangle>0$ at most one sign can be wrong, and then the normalized gap cannot exceed $d$. The upper bound is $d/2$. The sign patterns $(+,-)$ and $(-,+)$ can each approach gap $d$, and their error probabilities for any signed rule sum to one. The optimum is exactly $d/2$. The gain concerns randomization of the measurement itself.

## Calendar geometry

There are ten menu-by-cutoff instances and four distinct menus. Three Thorpe menus recur across cutoffs. One Golosov menu enters in 2020. The calendar sets contain 9, 10 and 14 binary reference pairs respectively. The single-purchase constraint means that repeated backbones cannot be purchased twice. Using the original option kernel and $\lambda=.25$, the solver checks 54,272 subsets. The largest numerical upper–lower gap is below $7.66\times10^{-11}$.

All ten randomized solutions improve on the best fixed single purchase by between $3.52\times10^{-6}$ and $3.56\times10^{-4}$ in normalized regret. Their risks range from 0.499354 to 0.499994 against 0.5 for uniform choice. Even the full bank gives losses between 0.499330 and 0.499994. Randomization closes 82.28% to 93.62% of the small gap between the best deterministic single observation and the full bank. In our decomposition each returned design gives at least 99.87% of its mass to uniform choice. The absolute gain remains very small under this representation.

Run from B_PAMPA with the archived source files in place.

~~~sh
python scripts/randomized_contrast.py --out results/frontier/randomized
python scripts/check_randomized_contrast.py --source results/frontier/randomized --out results/frontier/randomized/crosscheck.json
~~~

The script inherits the archived eligibility filters. Only the target and reference structures enter the optimization. It compares 36 random small cases with explicit orthant enumeration using nonnegative least squares, tests five symmetric examples with both one and two available measurements, and tests the zero-information and full-information extremes. The results include the upper and lower bounds, the signed design masses, and the probability masses for the dual certificate. The least significant bits of the LP solution can vary across numerical libraries.

The separate numerical check reconstructs the kernel using the sparse counting implementation, then projects onto all 54,272 closed sign cones by nonnegative least squares on their polars. It solves the resulting full LP for each menu and recalculates every dual witness using QR decomposition. The largest difference between the full LP optimum and the returned upper bound was below 7.65 × 10⁻¹¹. The largest absolute discrepancies for the upper and lower certificates were below 1.12 × 10⁻¹⁶. Both computations use the same structure inventory and the HiGHS LP solver.
