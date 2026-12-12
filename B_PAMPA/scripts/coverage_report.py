"""B_22–24 paired descriptive summaries on the new partitions only.

Each included parent occurrence has weight one. Repeated partitions share
outcomes. Leave-one-library ranges delete evaluation rows without refitting
or changing purchases. Neither diagnostic provides independent replicates.
"""
from pathlib import Path

import numpy as np
import pandas as pd


FOCUS = 16
CAPS = (4, 8, 16, 32)
REPS = tuple(range(1, 21))
ARMS = ("cover_gap", "margin_matched", "random_matched", "quota_matched", "cover_uniform")
FULL, DIRECT, CROSS = "reuse_residual", "direct_only", "cross_protocol"
TOL = 1e-7


def _costs(p):
    purchased = p.loc[p.measured, ["rep", "block", "options"]]
    return purchased.groupby(["rep", "block", "options"], observed=True).size().sort_index()


def _aligned(chunk, cap):
    """A separate matching check before comparing different purchase rules."""
    if set(chunk.policy) != set(ARMS):
        raise ValueError("Incomplete policy grid")
    keys = ["rep", "group_id"]
    fixed = ["block", "backbone_id", "protocol_id", "options"]
    if chunk[keys+fixed+["measured", "supported"]].isna().any().any():
        raise ValueError("Missing B_22–24 identifiers or flags")
    result = {}
    for arm in ARMS:
        p = chunk.loc[chunk.policy.eq(arm)].set_index(keys, verify_integrity=True, drop=False)
        # Keep the same row order for paired NumPy indexing below.
        if arm == "cover_gap":
            index = p.index
            p = p.reset_index(drop=True)
            if (set(p.rep) != set(REPS) or set(p.block) != set(range(5))
                    or p.groupby("rep").block.nunique().ne(5).any()
                    or p.groupby("group_id", observed=True).size().ne(len(REPS)).any()
                    or p.groupby("group_id", observed=True)[fixed[1:]].nunique().ne(1).any().any()):
                raise ValueError("Incomplete or inconsistent parent grid")
            if (p.cross_supported.isna().any() or (p.cross_supported & ~p.supported).any()
                    or (p.measured & p.cross_supported).any()):
                raise ValueError("Invalid cross-protocol eligibility flags")
            meta = p[fixed]
            bill = _costs(p)
            if p.loc[p.measured].groupby(["rep", "block"]).options.sum().gt(cap).any():
                raise ValueError("Measurement cap exceeded")
        else:
            if len(p) != len(index):
                raise ValueError("Different numbers of target menus")
            p = p.reindex(index).reset_index(drop=True)
            if not p[fixed].equals(meta) or not _costs(p).equals(bill):
                raise ValueError("Unmatched queries, blocks or menu size counts")
        modes = [DIRECT, FULL, "reuse_zero", "flat_donor"]
        if arm == "cover_gap":
            modes.append(CROSS)
        cols = [f"{metric}_{mode}" for mode in modes for metric in ("loss", "hit")]
        vals = p[cols].to_numpy(float)
        if (not np.isfinite(vals).all() or (vals[:, 0::2] < -TOL).any()
                or (vals[:, 1::2] < -TOL).any() or (vals[:, 1::2] > 1+TOL).any()
                or not np.allclose(vals[p.measured.to_numpy(bool)], np.tile([0., 1.], len(modes)),
                                   atol=TOL, rtol=0)):
            raise ValueError("Invalid outcomes or a purchased optimum was missed")
        result[arm] = p
    return result


def _compare(tag, a, b, keep, repeats, libraries):
    """The signed difference always subtracts comparator from focal strategy."""
    x, y = tag["mode"], tag["control_mode"]
    z = a.loc[keep, ["rep", "group_id", "protocol_id", "backbone_id"]].copy()
    if z.empty:
        raise ValueError("No paired observations for the requested comparison")
    for metric, label in (("loss", "regret"), ("hit", "hit")):
        z[label] = a.loc[keep, metric+"_"+x]
        z["control_"+label] = b.loc[keep, metric+"_"+y]
        z["delta_"+label] = z[label] - z["control_"+label]
    delta = z.delta_regret
    by_rep = z.groupby("rep", observed=True)
    by_lib = z.groupby("protocol_id", observed=True)
    terms = ["regret", "control_regret", "delta_regret", "hit", "control_hit", "delta_hit"]
    per_rep = by_rep[terms].mean()
    per_rep["occurrences"] = by_rep.size()
    repeats.append(per_rep.reset_index().assign(**tag))
    stats = by_lib[terms].mean()
    stats["occurrences"] = by_lib.size()
    denom = (len(z) - stats.occurrences).replace(0, np.nan)
    stats["omit_delta_regret"] = (delta.sum() - by_lib.delta_regret.sum()) / denom
    stats["omit_delta_hit"] = (z.delta_hit.sum() - by_lib.delta_hit.sum()) / denom
    if tag["budget"] == FOCUS:
        libraries.append(stats.reset_index().assign(**tag))
    return dict(**tag, **z[terms].mean().to_dict(), occurrences=len(z),
                parents=z.group_id.nunique(), libraries=z.protocol_id.nunique(),
                backbones=z.backbone_id.nunique(), repeats=len(per_rep),
                lower_repeats=int(per_rep.delta_regret.lt(-TOL).sum()),
                higher_hit_repeats=int(per_rep.delta_hit.gt(TOL).sum()),
                repeat_min=per_rep.delta_regret.min(), repeat_max=per_rep.delta_regret.max(),
                lower_libraries=int(stats.delta_regret.lt(-TOL).sum()),
                library_equal_delta=stats.delta_regret.mean(),
                backbone_equal_delta=z.groupby("backbone_id", observed=True).delta_regret.mean().mean(),
                omit_min=stats.omit_delta_regret.min(), omit_max=stats.omit_delta_regret.max(),
                omit_hit_min=stats.omit_delta_hit.min(), omit_hit_max=stats.omit_delta_hit.max(),
                improved_fraction=delta.lt(-TOL).mean(), harmed_fraction=delta.gt(TOL).mean(),
                lower=bool(delta.mean() < -TOL))


def write(out: Path, table: pd.DataFrame) -> dict:
    """Write paired results. Rep 0 is reserved for the separate replay audit."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    if not set(table.rep).issubset({0, *REPS}):
        raise ValueError("Invalid partition identifier")
    fresh = table.loc[table.rep.isin(REPS)].copy()
    # Saved draws use string identifiers. Keep any numeric IDs from fresh
    # draws in the same namespace when resuming a partially completed run.
    for column in ("group_id", "protocol_id", "backbone_id"):
        fresh[column] = fresh[column].astype("string")
    targets = sorted(fresh.target.unique())
    if (len(targets) != 2 or fresh[["target", "budget"]].isna().any().any()
            or set(fresh.budget) != set(CAPS)):
        raise ValueError("Both studies and all budgets are required")
    summary, equal, transfer, repeats, libraries = [], [], [], [], []
    results = {}
    for target in targets:
        for cap in CAPS:
            chunk = fresh.loc[fresh.target.eq(target) & fresh.budget.eq(cap)]
            arms = _aligned(chunk, cap)
            a = arms["cover_gap"]
            all_rows = np.ones(len(a), dtype=bool)
            pending = ~a.measured.to_numpy(bool)
            base = dict(target=target, budget=cap, policy="cover_gap")
            spent = float(a.loc[a.measured, "options"].sum() / (5*len(REPS)))
            support = dict(mean_spent_per_block=spent, mean_purchased_per_block=float(
                a.measured.sum() / (5*len(REPS))), mean_remaining=pending.sum()/len(REPS),
                supported_fraction=float(a.loc[pending, "supported"].mean()),
                cross_supported_fraction=float(a.loc[pending, "cross_supported"].mean()))
            tag = dict(**base, stage="B22", primary=cap == FOCUS, scope="unmeasured",
                       control_policy="cover_gap", mode=FULL, control_mode=DIRECT)
            row = _compare(tag, a, a, pending, repeats, libraries)
            summary.append(dict(**row, **support))
            if cap == FOCUS:
                results[str(target)] = dict(b22_delta=float(row["delta_regret"]),
                                            b22_lower_repeats=int(row["lower_repeats"]))

            for other in ARMS[1:]:
                b = arms[other]
                common = pending & ~b.measured.to_numpy(bool)
                for scope, keep in (("all", all_rows), ("common_unmeasured", common)):
                    tag = dict(**base, stage="B23", scope=scope, mode=FULL, control_mode=FULL,
                               control_policy=other,
                               primary=cap == FOCUS and scope == "all" and other == "margin_matched")
                    row = _compare(tag, a, b, keep, repeats, libraries)
                    direct = a.loc[keep, "loss_"+DIRECT] - b.loc[keep, "loss_"+DIRECT]
                    equal.append(dict(**row, mean_spent_per_block=spent,
                                      direct_only_delta=direct.mean(),
                                      incremental_reuse_delta=row["delta_regret"]-direct.mean()))
                    if tag["primary"]:
                        results[str(target)]["b23_delta"] = float(row["delta_regret"])

            # Cross-protocol eligibility is a property of the support set,
            # never a filter on the evaluation population. Keep all fallbacks.
            for mode, control in ((CROSS, DIRECT), (CROSS, FULL), (CROSS, "flat_donor"),
                                  (FULL, "flat_donor"), ("flat_donor", DIRECT),
                                  ("reuse_zero", DIRECT)):
                tag = dict(**base, stage="B24", scope="unmeasured", mode=mode,
                           control_mode=control, control_policy="cover_gap",
                           primary=cap == FOCUS and mode == CROSS and control == DIRECT)
                row = _compare(tag, a, a, pending, repeats, libraries)
                transfer.append(dict(**row, **support))
                if tag["primary"]:
                    results[str(target)]["b24_delta"] = float(row["delta_regret"])

    pd.DataFrame(summary).to_csv(out/"coverage_summary.csv", index=False)
    pd.DataFrame(equal).to_csv(out/"coverage_equal_cost.csv", index=False)
    pd.DataFrame(transfer).to_csv(out/"coverage_transfer.csv", index=False)
    pd.concat(libraries, ignore_index=True).to_csv(out/"coverage_libraries.csv", index=False)
    pd.concat(repeats, ignore_index=True).to_csv(out/"coverage_repetitions.csv.gz", index=False)
    counts = {name+"_lower": sum(v[name+"_delta"] < -TOL for v in results.values())
              for name in ("b22", "b23", "b24")}
    return dict(repeats=len(REPS), primary_budget=FOCUS, targets=len(results),
                by_target=results, **counts)
