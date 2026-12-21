# A randomized measurement plan can strictly improve the guaranteed gain

## Claim

One group with four candidates and a budget of two measurements suffices. Under the example below, the best deterministic plan guarantees a gain of zero over measuring the two highest predicted means. A fair coin choosing between two other plans guarantees a gain of $1/6$ in dimensionless loss units. Both coin outcomes spend exactly two measurements. This is an exact finite example with synthetic scores.

## Rules and timing

The plan must measure the predicted leader and one challenger. It recommends the larger measured score. Regret $R$ is the group's largest score minus the recommended score. There is one common loss
$$
f(r)=\eta\,\mathbf{1}\{r>0\}+\int_0^r s(t)\,dt,
\qquad 0\le\eta\le1,\quad 1\le s(t)\le3.
$$
An adversary sees the plan probabilities and fixes $f$ before the coin or scores are realized. The objective is to maximize the minimum of $\mathbb E[f(R_{LA})-f(R_{\rm plan})]$. The expectation includes both the coin and the score scenario, sampled independently.

## Scores and possible measurements

The six equally likely scenarios have three distinct score vectors. Multiplicities count repeated vectors.

| Multiplicity | L | A | B | C | Regret LA | Regret LB | Regret LC |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 0 | 4 | −5 | −5 | 0 | 4 | 4 |
| 3 | 0 | −3 | 3 | −5 | 3 | 0 | 3 |
| 1 | 0 | −3 | −5 | 15 | 15 | 15 | 0 |

The predicted means, computed from these same scenarios, are $0,-2/3,-1,-5/3$ in column order. The baseline is therefore LA. Feasibility leaves exactly three plans. Write $x=\eta+\int_0^3s$, $y=\int_3^4s$ and $z=\int_4^{15}s$. These quantities range independently over $[3,10]$, $[1,3]$ and $[11,33]$. In six times the expected gain, LA gives zero, LB gives $x-2y$, and LC gives $-x-y+z$. The three worst gains after division by six are $0,-1/2,-1/3$.

## Matching lower and upper bounds

For probability $q$ on LB and $1-q$ on LC, six times the expected gain is
$$
(2q-1)x-(1+q)y+(1-q)z.
$$
At $q=1/2$ the uncertain term $x$ cancels, including the penalty for any miss. The minimum is $-3(3/2)+11/2=1$ before division by six. For the converse, fix $\eta=0$ and slopes $7/3,3,1$ on $[0,3)$, $[3,4)$, $[4,\infty)$, respectively. Then $(x,y,z)=(7,3,11)$ and the gains of LA, LB and LC are $0,1/6,1/6$. Linearity bounds every distribution over the three plans by $1/6$. The bounds meet.

Four candidates are minimal for strict improvement in this single-group, fixed-leader, exactly-two-read setting. With three candidates there is only one alternative to the baseline. Mixing that alternative with the baseline multiplies its guaranteed gain by its probability, so one of the two pure plans is optimal.

## Interpretation and check

The fair mixture ties the baseline's hit probability of $1/3$ and improves ordinary expected regret by $2/3$. Its cumulative regret distribution minus the baseline's is zero below 3, $-1/4$ from 3 to 4, $1/12$ from 4 to 15, and zero thereafter. The positive guarantee concerns the specified class of losses in expectation. If the adversary could see the realized plan before choosing the loss, the fair mixture would instead guarantee $(-1/2-1/3)/2=-5/12$.

Run `python -B toy/verify.py` from the directory containing the toy folder. The script reconstructs the feasible plans, checks all 16 vertices for the penalty atom and the three interval-average slopes, verifies the dual certificate using fractions, and checks the gain by integrating the signed cumulative distribution. Slopes outside the observed range do not affect the example.
