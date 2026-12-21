# When can any exact-budget schedule improve on Top two?

This sensitivity calculation uses the nine fixed forecast laws in `inputs` and the width-three contamination box in `ADDENDUM.md`. It does not read the held-out response tables. The threshold describes the existence of a strictly improving forecast decision. It does not estimate a contamination frequency or prescribe a replacement for a frozen policy.

## Result

| Forecast | Groups | Critical contamination probability, % | Omitted runner-up | Additional ranks bought in two other groups |
|---|---:|---:|---:|---|
| ExpansionRx Papp | 74 | 6.247963 | 1 | 4, 4 |
| ExpansionRx Papp, ExtraTrees | 74 | 5.582594 | 1 | 3, 3 |
| ExpansionRx solubility | 105 | 6.680109 | 1 | 3, 3 |
| ExpansionRx HLM | 35 | 4.973339 | 1 | 3, 3 |
| ExpansionRx MLM | 59 | 5.382593 | 1 | 3, 3 |
| ExpansionRx efflux | 74 | 5.581398 | 1 | 3, 3 |
| Biogen solubility | 41 | 7.648650 | 1 | 3, 3 |
| Biogen HLM | 55 | 8.586175 | 1 | 3, 3 |
| Biogen efflux | 41 | 6.723362 | 1 | 3, 3 |

Ridge is used unless otherwise stated. The numbers in the table are rounded for comparison. The complete probability brackets in `certificate/critical.csv` have width at most $4.18\times10^{-10}$ on the probability scale. These are numerical bounds conditional on the finite forecast samples. They carry no sampling or model uncertainty interpretation.

A lower-bound witness in every case skipped a single group, kept its predicted leader, and used the two released readings to expand two other pairs to triples. In the primary Papp forecast, both triples included the fourth-ranked prediction. All other groups retained Top two. This small departure can sustain a positive advantage very close to the boundary. The magnitude of that advantage can be arbitrarily small. At 5% contamination, strict improvement remains possible in eight forecasts. At 10% it is impossible in all nine under this box model.

## Threshold and optimization

Let $G$ be the number of groups and $B$ the Top two schedule. For a feasible schedule $p$, let $V_p(f)$ be the forecast mean of $f(R_B)-f(R_p)$ across groups and draws. Let $q_p$ be the fraction of groups in which $p$ omits the predicted runner-up. Skipping a group retains the leader. Every opened group measures the leader and one or more challengers. A schedule that never omits a runner-up must spend at least two readings everywhere. The exact budget $2G$ then forces $p=B$. Thus $q_p\ge 1/G$ for every other pure schedule.

Write $f(r)=h\mathbf 1_{r>0}+\int_0^r s(t)dt$ with $0\le h\le1$ and $1\le s\le3$. The same penalty applies to all groups, the schedule lottery and both contamination components. For any $f$, a width-$D$ box permits the runner-up alone at the upper endpoint in every group, with all other candidates at the lower endpoint. This simultaneously attains the worst excess loss $q_p f(D)$ for all schedules. Indeed the schedule cannot lose when it includes both baseline candidates, and its loss advantage is bounded below by $-f(D)$ otherwise. Here $D=3$ affects the contaminating law only. Forecast regrets remain uncapped.

For $0\le\epsilon<1$ write $\lambda=\epsilon/(1-\epsilon)$. After removing the positive factor $1-\epsilon$, the robust gain of a lottery $w$ is
$$
\min_f\left[V_w(f)-\lambda q_w f(D)\right],\qquad
V_w=\sum_p w_p V_p,\quad q_w=\sum_p w_p q_p.
$$
Mixing in $B$ scales the gain without changing its sign. Over the remaining schedules, the critical odds equal
$$
\lambda_* = \max_w\min_f \frac{V_w(f)}{q_w f(D)}
=\min_f\max_{p\ne B}\frac{V_p(f)}{q_p f(D)}.
$$
For the equality, set $u_p=w_p q_p/q_w$. This is a bijection of simplices, with inverse weights proportional to $u_p/q_p$. For finite samples, only integrals of slopes between adjacent pooled regret values, zero and $D$ matter. Write the penalty vector as $b=(h,s_1,\ldots,s_J)$ on these intervals and $c_D^\top b=f(D)$. The normalized vectors $\gamma=b/f(D)$ are a compact convex polytope after introducing $t=1/f(D)$. The payoff is bilinear in $u$ and $\gamma$, so finite-dimensional minimax applies. Strictly positive guaranteed forecast gain is attainable below $\lambda_*$ and impossible at or above it. All nine thresholds are positive. The critical probability is $\lambda_* /(1+\lambda_*)$.

## Finding a candidate witness

Restrict slopes to bins of width $1/8$ up to four plus the unbounded tail. This shrinks the adversary class and gives an upper approximation. Write $v_p^\top b=V_p(f)$ using the hit difference and integrated forecast CDF differences. The linear program minimizes $\lambda$ over
$$
v_p^\top\gamma-\lambda q_p\le0,\quad
c_D^\top\gamma=1,\quad 0\le\gamma_0\le t,\quad
t\le\gamma_j\le3t,\qquad (3D+1)^{-1}\le t\le D^{-1}.
$$
One schedule row per call is added by `design.oracle`, an exact-budget dynamic program maximizing the left side averaged over groups. A feasible normalized penalty with maximum residual $r$ gives an upper bound $\lambda+G\max(0,r)$ in exact arithmetic. The schedule row multipliers $y_p$ have $\sum y_p q_p=1$ at optimum and yield lottery weights $w_p=y_p/\sum y_p$. We used HiGHS dual simplex, primal and dual feasibility tolerances $10^{-10}$, stopping when $Gr\le10^{-8}$, a repeated column, or 150 iterations. All nine instances stopped in three to five iterations with one positive multiplier. The script specifically checks pure support before the integer proof below.

For that feasible witness, `exposure.underbox` evaluates all forecast jumps without binning. Let $C(z)=\Pr(R_w\le z)-\Pr(R_B\le z)$ and $A(z)=C(z)-\lambda q_w\mathbf1_{z<D}$. Then
$$
\min_f [V_w(f)-\lambda q_w f(D)]
=\min(0,A(0))+\int_0^\infty\min(A(z),3A(z))dz.
$$
This decreases strictly in odds since $f(D)\ge D$ and $q_w>0$. Bisection to width $10^{-12}$ brackets its zero numerically. The floating-point LP and bisection nominate witnesses only.

## Verifying both ends using integer arithmetic

Each group has $M=8192$ fixed forecast draws. With $S=2^{40}$, replace each positive sampled regret $r$ by $\max(1,\lfloor Sr\rfloor)/S$ and keep zero exact. The jump indicator is unchanged, and every penalty value moves by at most $3/S$. Thus every mean gain moves by at most $6/S$, uniformly over schedules and penalties. $D$ is represented exactly.

1. Set $N=10^{12}$ and $k=\lfloor N(L-4G/S)\rfloor$, with $L$ the numerical left bisection endpoint. For this candidate lower odds $k/N$, the integer CDF sweep evaluates the preceding integral with the quantized regrets. The signed CDF counts use denominator $NGM$. The area including the atom uses denominator $NGMS$. In every case the minimum exceeds $6/S$. This proves the lower bound independently of LP accuracy.
2. Take the minimizing penalty from that sweep, with $h=1$ precisely when $A(0)<0$, slope three on negative intervals and one elsewhere. It is an admissible witness for an upper bound on every schedule. Let $d=S f(D)$, $m_p=Gq_p$ and $a_p$ be the sum of $S[f(R_B)-f(R_p)]$ over all groups and draws on the quantized support. Reprice all feasible schedules by an integer dynamic program computing $T=\max_p (N a_p-k m_p M d)$. The baseline ensures $T\ge0$. Since $m_p\ge1$ off baseline, restoring the rounding error gives
$$
\frac{k}{N} \le \lambda_* \le \frac{k}{N}+\frac{T+6GMN}{NMd}.
$$
3. Apply the increasing odds-to-probability map to both rational endpoints and round the lower endpoint down and the upper endpoint up to 12 decimal places. The integer DP and direct feasible witness control the final interval. No assumption that the binned optimum equals the continuous optimum is required.

## Reproduction

Run `python -B frontier/critical.py` from the directory containing `BEFORE_SCORES.sha256`. An optional argument selects a different output directory. The script checks all nine input digests and the two source module digests before recomputing. The JSON certificates contain the supporting action sets and weights, the full penalty witness, the exact integer residual, and both scaling constants. Candidate indices in the JSON files are zero-based. The table uses one-based ranks. Rebuilding needs NumPy, SciPy and threadpoolctl. The assertion of pure support applies to these fixed snapshots and does not extend to arbitrary inputs.
