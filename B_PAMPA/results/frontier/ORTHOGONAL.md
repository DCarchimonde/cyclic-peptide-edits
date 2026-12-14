# One observation can have arbitrarily many distinct tradeoffs

Fix $0<c<1$. Take $n$ orthonormal references $v_j=e_j$ and unit target
$a=\sqrt{c/n}\sum_{j=1}^{n}e_j+\sqrt{1-c}\,e_{n+1}$.
The unknown parameter is any nonzero vector. Loss is expected binary regret divided by its norm. One reference may be measured. For each parameter the policy must have expected regret at most $1+\eta$ times the regret of a uniform draw, $0\le\eta\le1$. The rules of [the general sign reduction](SCALE_FREE.md) and [the cap](CAP.md) apply.

**Theorem.** The optimal risk as a function of $\eta$ has exactly $\lceil n/2\rceil$ strictly decreasing affine pieces followed by a constant. With $u_k=\sqrt{1-ck/n}$, the decreasing lines are

$$
L_k(t)=\frac{u_k}{2}(1-t+2kt/n),
\qquad k=0,\ldots,\lceil n/2\rceil-1.
$$

Starting at zero, each line ends at

$$
T_k=\frac{u_k-u_{k+1}}{u_k(1-2k/n)-u_{k+1}(1-2(k+1)/n)}
=\frac{c}{2+c-(4k+2)c/n+2u_k u_{k+1}}.
$$

The optimal signed weight on each reference is $\min(\eta,T_{\lceil n/2\rceil-1})/n$. One implementation draws a reference uniformly, follows its sign with probability $(1+\min(\eta,T_{\lceil n/2\rceil-1}))/2$ and splits ties evenly.

**Proof.** Permuting the observations preserves the problem. The objective is convex in signed weights, so permutation averaging produces an optimum with common coordinates $t/n$. Negative $t$ loses to zero on the all-positive sign vector. With $k$ negative observations the projection of the target onto the corresponding cone simply zeros those $k$ components. Its norm is $u_k$, giving $L_k$. Consequently $V_n(\eta)=\min_{0\le t\le\eta}\max_{0\le k\le n} L_k(t)$.

At fixed $t\in[0,1]$ the function $f_t(z)=\sqrt{1-cz}(1-t+2tz)$ is strictly concave on $[0,1]$. The consecutive increments of $f_t(k/n)$ strictly decrease in $k$. Each increment with $k<n/2$ is affine in $t$, negative at zero and positive at one. For $n\ge2$ its interval ends at or before $2/3$ and $f_1'(z)=(2-3cz)/\sqrt{1-cz}>0$ there. For $n=1$ compare the endpoints directly. Each such increment has exactly one zero $T_k$ in $(0,1)$, and the next increment is still negative at that zero. Thus these zeros increase strictly. Solving the equality and rationalizing gives the expressions above. The maximizing index advances by one at each zero. Each active line until the last crossing strictly decreases, with distinct slope. The next line is constant or increasing, so the envelope can never improve by using a larger $t$. This proves the theorem.

**Closed form at unrestricted slack.** For $n=2m$ the plateau is $u_m/2$. For $n=2m+1$ the plateau is $u_m u_{m+1}/(u_m+u_{m+1})$. Both follow by evaluating the last intersection. In contrast the best deterministic choice has unrestricted normalized risk $\sqrt{1-c/n}/(1+\sqrt{1-c/n})$, which tends to $1/2$. The randomized optimum tends to $\sqrt{1-c/2}/2$, strictly smaller for any fixed positive $c$.

**Limiting curve.** Write $\alpha=c/(4+c)$ and $\beta=c/(4-2c)$. The uniform limit on $[0,1]$ is

$$
V_\infty(\eta)=
\begin{cases}
(1-\eta)/2 & 0\le\eta\le\alpha,\\
(2\eta/c)\left[(2-c+c/\eta)/6\right]^{3/2} & \alpha<\eta<\beta,\\
\sqrt{1-c/2}/2 & \beta\le\eta\le1 .
\end{cases}
$$

Maximize $f_t(z)/2$ over continuous $z\in[0,1]$. For $t\le\alpha$ the maximum occurs at zero. The interior maximizer $(4+c)/(6c)-1/(6t)$ reaches $1/2$ at $t=\beta$. Until then the maximum decreases, and thereafter its value is bounded below by the constant $f_t(1/2)/2$. Substitution yields the formula. Both endpoints lie on the grid. At an interior maximizer the derivative vanishes, so rounding to the nearest grid point loses at most $\sup_{z,t}|f_t''(z)|/(16n^2)$ in risk. This bound is finite for fixed $c<1$ and survives minimization over $t\le\eta$.

**Numerical check.** See [the calculation](../../scripts/orthogonal_frontier.py) and [results](orthogonal/checks.json). Each sign-cone radius was recomputed by nonnegative least squares. A full signed LP, without the symmetry reduction, checked every endpoint, breakpoint and interval midpoint in 48 geometries ($n=1,\ldots,12$ and $c=.1,.5,.75,.99$). All 480 primal, dual and predicted values agreed within $2.78\times10^{-15}$. These are synthetic mathematical examples. They do not estimate the observed effect of any measurement in the permeability archive.
