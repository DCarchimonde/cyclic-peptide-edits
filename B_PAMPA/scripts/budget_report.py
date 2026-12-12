"""B_19. Parent-level summaries of repeated decisions under a per-block assay budget."""
from pathlib import Path

import numpy as np
import pandas as pd


TARGETS = ("2020_Townsend", "2021_Kelly")
SCENARIOS = ("single", "shared")
BUDGETS = (2, 4, 8, 16, 32)
FOCUS = "adaptive_kg"
MAIN = ("query_trace", "query_nearest")
CONTROLS = MAIN + ("adaptive_gap", "static_kg", "contrast_d_opt", "random", "frozen")
DIRECT = ("direct_margin", "direct_random")
KEY = ["target", "scenario", "budget", "method"]
TOL = 1e-7


def _check_grid(parents, spend):
    for table, identifiers, numbers in [
        (parents, ["group_id", "protocol_id", "backbone_id"], ["options", "regret", "hit", "measured"]),
        (spend, [], ["sites", "n_parents", "spent"]),
    ]:
        if (table[KEY + ["block"] + identifiers].isna().any().any()
                or not np.isfinite(table[numbers].to_numpy(float)).all()):
            raise ValueError("Incomplete or nonfinite reporting inputs")
    if (parents.duplicated(KEY + ["group_id"]).any() or spend.duplicated(KEY + ["block"]).any()
            or parents.options.lt(2).any() or parents.regret.lt(-TOL).any()
            or not parents.hit.between(-TOL, 1 + TOL).all()
            or not parents.measured.between(-TOL, 1 + TOL).all()
            or spend.spent.lt(-TOL).any() or (spend.spent > spend.budget + TOL).any()):
        raise ValueError("Unexpected parent, decision or measurement count")
    grid = {(t, s, b, m) for t in TARGETS for s in SCENARIOS for b in BUDGETS
            for m in (FOCUS,) + CONTROLS + DIRECT}
    if any(set(frame.groupby(KEY).groups) != grid for frame in (parents, spend)):
        raise ValueError("Incomplete series, scenario, budget or policy grid")


def _summary(p, cost, budget, method):
    block = p.groupby("block")
    sites = block.options.sum()
    checks = cost.reindex(sites.index)
    if (len(sites) != len(cost) or not checks.sites.eq(sites).all()
            or not checks.n_parents.eq(block.size()).all() or len(cost) < 2):
        raise ValueError("Spending ledger disagrees with target blocks")
    direct = method in DIRECT
    if direct:
        # Each revealed parent consumes all its options, possibly leaving budget unused.
        spent = (p.measured * p.options).groupby(p.block).sum()
        if not np.allclose(spent, checks.spent, rtol=0, atol=TOL):
            raise ValueError("Direct spend disagrees with the measured parent fractions")
    elif (p.measured.abs().gt(TOL).any()
          or not np.allclose(checks.spent, 0 if method == "frozen" else budget, rtol=0, atol=TOL)):
        raise ValueError("Expected zero target measurements and fixed calibration spend")

    # The tail is defined over per-parent mean regret, after averaging the repeated draws.
    # It is not a quantile of assay noise or a confidence interval.
    k = (len(p) + 9) // 10
    return dict(context="direct_allowed" if direct else "unmeasured_targets",
                parents=len(p), blocks=len(cost), target_sites=int(sites.sum()),
                blocks_fully_affordable=int(sites.le(budget).sum()),
                mean_spent=checks.spent.mean(), total_spent=checks.spent.sum(),
                spent_per_parent=checks.spent.sum()/len(p), measured_fraction=p.measured.mean(),
                regret=p.regret.mean(), hit=p.hit.mean(), p90_regret=p.regret.quantile(.90),
                tail10_regret=p.regret.nlargest(k).mean(),
                block_regret=block.regret.mean().mean(),
                backbone_regret=p.groupby("backbone_id").regret.mean().mean(),
                protocol_regret=p.groupby("protocol_id").regret.mean().mean())


def _contrast(p, other, a, b):
    # Both tables use the same sorted group_id index and held-out blocks, even at unequal cost.
    diff = p.regret - other.regret
    by = diff.groupby(p.block)
    omitted = (diff.sum() - by.sum()) / (len(p) - by.size())
    return dict(comparator=b["method"], comparator_budget=b["budget"], parents=len(p),
                blocks=a["blocks"], kg_spent=a["mean_spent"], control_spent=b["mean_spent"],
                kg_regret=a["regret"], control_regret=b["regret"], d_regret=diff.mean(),
                kg_hit=a["hit"], control_hit=b["hit"], d_hit=a["hit"] - b["hit"],
                d_tail10=a["tail10_regret"] - b["tail10_regret"],
                d_backbone=diff.groupby(p.backbone_id).mean().mean(),
                d_protocol=diff.groupby(p.protocol_id).mean().mean(), d_block=by.mean().mean(),
                lower_blocks=int(by.mean().lt(-TOL).sum()),
                omit_min=omitted.min(), omit_max=omitted.max(), lower=bool(diff.mean() < -TOL))


def write_report(out: Path, parents: pd.DataFrame, spend: pd.DataFrame) -> dict:
    """Compare strategies within a series. No repeated support draw is an independent target."""
    _check_grid(parents, spend)
    parts = {k: v.set_index("group_id").sort_index() for k, v in parents.groupby(KEY)}
    costs = {k: v.set_index("block") for k, v in spend.groupby(KEY)}
    rows, comparisons, practical = {}, [], []
    meta = ["block", "protocol_id", "backbone_id", "options"]
    for key, p in parts.items():
        target, scenario, budget, method = key
        ref = parts[target, scenario, 16, FOCUS]
        if not ref[meta].equals(p[meta]):
            raise ValueError("Comparisons require the same target parents, options and block assignments")
        rows[key] = dict(zip(KEY, key), **_summary(p, costs[key], budget, method))

    for target in TARGETS:
        for scenario in SCENARIOS:
            for budget in BUDGETS:
                key = (target, scenario, budget, FOCUS)
                a = rows[key]
                group = dict(target=target, scenario=scenario, budget=budget)
                # Direct testing is an alternative use of the assay budget. The outcome here
                # includes revealed targets, so it is not an estimate of holdout performance.
                for method in DIRECT:
                    alt = (target, scenario, budget, method)
                    b = rows[alt]
                    practical.append(dict(**group, **_contrast(parts[key], parts[alt], a, b),
                                          target_sites=b["target_sites"],
                                          blocks_fully_affordable=b["blocks_fully_affordable"],
                                          direct_measured_fraction=b["measured_fraction"],
                                          direct_unused_per_block=budget - b["mean_spent"],
                                          frozen_regret=rows[target, scenario, budget, "frozen"]["regret"]))
                if scenario != "shared" or budget != 16:
                    continue
                for method, limit in [(m, 16) for m in CONTROLS] + [("query_trace", 32)]:
                    alt = (target, scenario, limit, method)
                    comparisons.append(dict(**group, primary=method in MAIN and limit == 16,
                                            **_contrast(parts[key], parts[alt], a, rows[alt])))

    main = pd.DataFrame(comparisons)
    practice = pd.DataFrame(practical)
    pd.DataFrame(list(rows.values())).to_csv(out / "budget_curve.csv", index=False)
    main.to_csv(out / "primary.csv", index=False)
    practice.to_csv(out / "practical.csv", index=False)
    first = main.loc[main.primary]
    same = practice.loc[practice.scenario.eq("shared") & practice.budget.eq(16)
                        & practice.comparator.eq("direct_margin")]
    return dict(primary_rows=len(first), lower_primary=int(first.lower.sum()),
                lower_both=int(first.groupby("target").lower.all().sum()),
                half_vs_full_lower=int(main.loc[main.comparator_budget.eq(32), "lower"].sum()),
                direct_margin_lower=int(same.d_regret.gt(TOL).sum()))
