"""Audit the GIBBON design using the forecast inputs and saved actions only.

Run with Python 3 from any directory. Uses a second implementation of
Definition 4 in Moss et al. (2021), with the same scrambled Sobol draws.
The independent budget recursion retains every legal action and every spend
from zero to 2G. In particular it never assumes monotone acquisition scores.
"""

from itertools import combinations
from pathlib import Path
import sys

import numpy as np
from scipy.special import erfcx, ndtri
from scipy.stats import qmc
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
from paths import all_input, load

LABELS = ("GIBBON", "GIBBON_prefix")
TOL = 1e-10


def check(condition, message):
    if not condition:
        raise ValueError(message)


def local_scores(target, group_index, sigma):
    """Use scaled erfc for the inverse Mills ratio and eigenvalues for logdet."""
    mu = np.array(target["mu"], dtype=float) / sigma
    n = len(mu)
    cov = 0.75 * np.array(target["K"]) + 0.25 * np.eye(n)
    check(np.allclose(np.diag(cov), 1), "Marginal variances must equal one.")
    u = qmc.Sobol(n, scramble=True, seed=741 + group_index).random_base2(12)
    z = ndtri(u.clip(1e-14, 1 - 1e-14)) @ np.linalg.cholesky(cov).T
    maxima = (np.vstack([z, -z]) + mu).max(axis=1)
    gamma = maxima[:, None] - mu
    # For large positive gamma, erfcx(-gamma/sqrt(2)) overflows to +inf.
    # Its reciprocal then correctly rounds to zero to working precision.
    with np.errstate(over="ignore"):
        mills = np.sqrt(2 / np.pi) / erfcx(-gamma / np.sqrt(2))
    correction = -0.5 * np.log1p(-gamma * mills - mills**2).mean(axis=0)
    check(np.isfinite(correction).all(), "Invalid variance correction.")
    scores = {(): 0.0}
    for size in range(1, n):
        for challengers in combinations(range(1, n), size):
            subset = (0,) + challengers
            eig = np.linalg.eigvalsh(cov[np.ix_(subset, subset)])
            check(min(eig) > 0, "Nonpositive eigenvalue.")
            scores[subset] = sum(correction[j] for j in subset) + 0.5 * np.log(eig).sum()
    return scores


def audit():
    seen = set()
    groups = drops = actions = negative = 0
    totals = np.zeros(len(LABELS), dtype=int)
    selected_negative = np.zeros_like(totals)
    smaller_ties = np.zeros_like(totals)
    minimum = np.full(len(LABELS), np.inf)
    max_error = max_budget_gain = 0.0
    print("panel groups prefix_drops any_exact any_cap prefix_exact prefix_cap")
    for _, key, d in all_input():
        check(key not in seen, "Panel name collision.")
        seen.add(key)
        saved = load(HERE / "plans" / (key + ".json"))
        targets = d["targets"]
        check(saved["groups"] == [t["ids"] for t in targets], key + " candidate mismatch")
        g = len(targets)
        groups += g
        budget = 2 * g
        dp = np.full((len(LABELS), budget + 1), -np.inf)
        dp[:, 0] = 0.0
        value = np.zeros(len(LABELS))
        spent = np.zeros(len(LABELS), dtype=int)
        panel_drops = 0
        for label in LABELS:
            plan = saved["plans"][label]
            check(len(plan) == 1 and plan[0]["weight"] == 1, key + " nonunique plan")
            check(len(plan[0]["sets"]) == g, key + " group count mismatch")
        for i, target in enumerate(targets):
            scores = local_scores(target, i, d["sigma"])
            actions += len(scores) - 1
            negative += sum(v < 0 for v in scores.values())
            prefix = {a: v for a, v in scores.items() if a == tuple(range(len(a)))}
            # Legal prefixes have lengths 0, 2, 3, ..., n. Compare k to k+1 for k >= 2.
            panel_drops += any(
                prefix[tuple(range(k + 1))] < prefix[tuple(range(k))] - 1e-12
                for k in range(2, len(target["ids"]))
            )
            for j, candidates in enumerate((scores, prefix)):
                chosen = tuple(saved["plans"][LABELS[j]][0]["sets"][i])
                check(chosen in candidates, key + " illegal action")
                value[j] += candidates[chosen]
                spent[j] += len(chosen)
                if chosen:
                    totals[j] += 1
                    selected_negative[j] += int(candidates[chosen] < 0)
                    minimum[j] = min(minimum[j], candidates[chosen])
                previous = dp[j].copy()  # Leaving the row unchanged permits a skip.
                for action, v in candidates.items():
                    cost = len(action)
                    if cost and cost <= budget:
                        dp[j, cost:] = np.maximum(dp[j, cost:], previous[:-cost] + v)
        drops += panel_drops
        exact = dp[:, budget] / g
        cap = dp.max(axis=1) / g
        recorded = np.array([saved["objective"][label] for label in LABELS])
        err = max(np.max(abs(recorded - exact)), np.max(abs(value / g - exact)))
        check(np.all(spent == budget), key + " budget mismatch")
        check(err <= TOL, key + " objective mismatch")
        max_error = max(max_error, err)
        max_budget_gain = max(max_budget_gain, max(cap - exact))
        smaller_ties += np.any(abs(dp[:, :-1] / g - cap[:, None]) <= TOL, axis=1)
        print(key, g, panel_drops, *(f"{x:.12g}" for x in (exact[0], cap[0], exact[1], cap[1])))
    check(groups > 0, "No forecast inputs found.")
    print(f"panels={len(seen)} group_instances={groups} prefix_drop_instances={drops}")
    print(f"nonempty_actions={actions} negative_actions={negative}")
    for j, label in enumerate(LABELS):
        print(f"{label} purchased={totals[j]} negative_purchased={selected_negative[j]} "
              f"min_purchase_score={minimum[j]:.12g} panels_lower_spend_within_tol_of_cap={smaller_ties[j]}")
    print(f"max_abs_exact_score_error_per_group={max_error:.12g}")
    print(f"max_cap_minus_exact_per_group={max_budget_gain:.12g} tolerance={TOL:g}")
    print("PASS independent scores, saved actions and exact-budget dynamic programming")


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        audit()
