"""B57. Paired decision accuracy across all eight measurement budgets.

All analyses condition on the same recorded purchases and predictions. Layouts
are averaged within parent. One draw of a cluster reweights all budgets,
endpoints and policies together. Only the declared integrated comparison can
produce provisional support.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import cluster_review as audit
import coverage_challenge as split
from support_design import SOURCES


REPORTS = ("decision_effects.csv", "decision_intervals.csv", "decision_status.json")
LEDGER = "experiment_losses_local.csv.gz"
SEED = 2026121357
REPS = tuple(range(1, 21))
GRID = tuple(range(2, 17, 2))
POLICIES = ("robust_choice", "matched_choice", "d_opt_binary", "query_trace_binary",
            "query_nearest_binary", "random_binary", "d_opt_exchange", "robust_exchange")
PAIRS = tuple((POLICIES[0], p) for p in POLICIES[1:]) + (("robust_exchange", "d_opt_exchange"),)
MAIN = ("robust_choice", "d_opt_binary")
CLUSTERS = ("protocol_id", "backbone_id")
ENDPOINTS = ("regret", "hit", "large_loss")
ID = ["target", "parent_id", "group_id", *CLUSTERS, "policy"]
COUNTS = {"2020_Townsend": 636, "2021_Kelly": 458}


def read_losses(path):
    fields = [*ID, "rep", "block", "budget", *ENDPOINTS]
    table = pd.read_csv(path, usecols=fields, dtype={k: str for k in ID},
                        low_memory=False, float_precision="round_trip")
    need = sum(COUNTS.values()) * len(REPS) * len(POLICIES) * len(GRID)
    if (len(table) != need or table.isna().any().any() or set(table.target) != set(COUNTS)
            or set(table.policy) != set(POLICIES) or set(table.budget) != set(GRID)
            or set(table.rep) != set(REPS) or set(table.block) != set(range(5))
            or table.parent_id.nunique() != sum(COUNTS.values())
            or table.group_id.nunique() != sum(COUNTS.values())):
        raise ValueError("Unexpected budget, arm, ID or incomplete decision ledger")
    for k in ID:
        if any(not name.strip() for name in table[k].unique()):
            raise ValueError("Empty identifier in "+k)
    for k in ENDPOINTS:
        # A single stream may be encoded as a boolean. Random losses have
        # already been averaged after 32 separate decisions and may be fractional.
        if table[k].dtype.kind == "O":
            table[k] = table[k].replace({"True": "1", "False": "0"})
        table[k] = table[k].astype(float)
    if (not np.isfinite(table[list(ENDPOINTS)].to_numpy()).all() or table.regret.lt(-audit.TOL).any()
            or not table.hit.between(0, 1).all() or not table.large_loss.between(0, 1).all()):
        raise ValueError("Missing or invalid outcome in decision ledger")
    return table


def cube(frame, n):
    """Align by explicit keys so file order cannot change a paired estimate."""
    parents = frame[["group_id", "parent_id", *CLUSTERS]].drop_duplicates()
    parents = parents.set_index("group_id", verify_integrity=True).sort_index()
    assignment = frame[["rep", "protocol_id", "block"]].drop_duplicates()
    if (len(parents) != n or parents.parent_id.nunique() != n
            or assignment.duplicated(["rep", "protocol_id"]).any()
            or len(assignment) != len(REPS)*parents.protocol_id.nunique()
            or assignment.groupby("rep").block.nunique().ne(5).any()):
        raise ValueError("Changed parent identity, protocol assignment or layout")
    keys = ["rep", "group_id", "policy", "budget"]
    expected = pd.MultiIndex.from_product([REPS, parents.index, POLICIES, GRID], names=keys)
    data = frame.set_index(keys, verify_integrity=True)[list(ENDPOINTS)]
    if len(data) != len(expected):
        raise ValueError("Unexpected number of comparisons")
    values = data.reindex(expected).to_numpy(float)
    if not np.isfinite(values).all():
        raise ValueError("Unmatched parent by layout, policy or measurement budget")
    return parents, values.reshape(len(REPS), n, len(POLICIES), len(GRID), len(ENDPOINTS))


def weights(labels, source_index, grouping_index):
    codes, levels = pd.factorize(labels, sort=True)
    k = len(levels)
    if k < 2 or (codes < 0).any():
        raise ValueError("Incomplete cluster labels")
    rng = np.random.default_rng([SEED, source_index, grouping_index])
    w = rng.multinomial(k, np.full(k, 1./k), size=audit.DRAWS).astype(float)
    return codes, np.bincount(codes, minlength=k).astype(float), w


def intervals(tags, delta, design, key, rows):
    codes, counts, w = design
    # delta axes are parent, budget (including integrated), endpoint.
    flat = delta.reshape(len(delta), -1)
    totals = np.zeros((len(counts), flat.shape[1]))
    np.add.at(totals, codes, flat)
    scaled = totals/counts[:, None]
    equal = scaled.mean(axis=0).reshape(delta.shape[1:])
    omitted = (flat.sum(axis=0)-totals)/(len(flat)-counts)[:, None]
    omitted = omitted.reshape((len(counts), *delta.shape[1:]))
    draws = (w @ totals)/(w @ counts)[:, None]
    draws = draws.reshape((audit.DRAWS, *delta.shape[1:]))
    lo, hi = np.quantile(draws, [.025, .975], axis=0)
    mean = delta.mean(axis=0)
    # Scope of each simultaneous interval is eight prefixes for a single
    # contrast, endpoint, study and grouping. The integrated row stands alone.
    radius = np.quantile(np.max(np.abs(draws[:, :-1]-mean[:-1]), axis=1), .95, axis=0)
    for j, tag in enumerate(tags):
        for m, name in enumerate(ENDPOINTS):
            simultaneous = not tag["integrated"]
            rows.append(dict(**tag, cluster=key, clusters=len(counts), endpoint=name,
                primary=tag["primary_pair"] and tag["integrated"] and key=="protocol_id" and name=="regret",
                delta=mean[j,m], equal_cluster_delta=equal[j,m],
                reweight_p025=lo[j,m], reweight_p975=hi[j,m],
                omit_min=omitted[:,j,m].min(), omit_max=omitted[:,j,m].max(),
                simultaneous_lo=mean[j,m]-radius[m] if simultaneous else None,
                simultaneous_hi=mean[j,m]+radius[m] if simultaneous else None))
    return dict(delta=float(mean[-1,0]), upper=float(hi[-1,0]), equal=float(equal[-1,0]))


def compare(idx, name, parents, values, effects, uncertainty):
    cluster = {k: weights(parents[k], idx, j) for j,k in enumerate(CLUSTERS)}
    parent_mean = values.mean(axis=0)
    by_layout = values.mean(axis=1)
    # Append the unweighted mean of all prefixes. Each parent has equal mass.
    per = np.concatenate([parent_mean, parent_mean.mean(axis=2, keepdims=True)], axis=2)
    layout = np.concatenate([by_layout, by_layout.mean(axis=2, keepdims=True)], axis=2)
    primary = {}
    for policy, control in PAIRS:
        a, b = POLICIES.index(policy), POLICIES.index(control)
        d = per[:,a]-per[:,b]
        ld = layout[:,a]-layout[:,b]
        if not np.allclose(d.mean(axis=0), ld.mean(axis=0), atol=1.e-10, rtol=0):
            raise ValueError("Layout and parent denominators disagree")
        tags = []
        for j, cost in enumerate((*GRID, None)):
            tag = dict(target=name, policy=policy, control=control, budget=cost,
                       integrated=cost is None, parents=len(parents), primary_pair=(policy,control)==MAIN)
            tags.append(tag)
            result = dict(**tag, layouts=len(REPS),
                lower_layouts=int((ld[:,j,0] < -audit.TOL).sum()),
                higher_layouts=int((ld[:,j,0] > audit.TOL).sum()),
                lower_parents=int((d[:,j,0] < -audit.TOL).sum()),
                higher_parents=int((d[:,j,0] > audit.TOL).sum()))
            for m, metric in enumerate(ENDPOINTS):
                result[metric] = per[:,a,j,m].mean()
                result["control_"+metric] = per[:,b,j,m].mean()
                result["delta_"+metric] = d[:,j,m].mean()
            effects.append(result)
        contrasts = {key: intervals(tags, d, design, key, uncertainty)
                     for key,design in cluster.items()}
        if (policy,control)==MAIN:
            primary = contrasts
    p, b = primary["protocol_id"], primary["backbone_id"]
    same_sign = p["equal"] < 0 and b["equal"] < 0
    return dict(delta_regret=p["delta"], protocol_upper=p["upper"],
                equal_protocol=p["equal"], equal_backbone=b["equal"],
                support=bool(p["delta"] < -audit.TOL and p["upper"] < 0 and same_sign))


def main(out: Path, threads: int):
    if (threads < 1 or SOURCES != COUNTS or audit.DRAWS != 5000 or audit.TOL != 1.e-7
            or tuple(audit.COLS) != ENDPOINTS):
        raise ValueError("Decision comparison protocol changed")
    path = out/LEDGER
    before = split.sha(path)
    ledger = read_losses(path)
    effects, uncertainty, primary = [], [], {}
    with threadpool_limits(limits=threads):
        for i, (name, n) in enumerate(COUNTS.items()):
            parents, values = cube(ledger.loc[ledger.target.eq(name)], n)
            primary[name] = compare(i, name, parents, values, effects, uncertainty)
            print(f"B57 {name} regret difference {primary[name]['delta_regret']:+.6f}", flush=True)
            del values
    if before != split.sha(path):
        raise ValueError("Decision ledger changed during comparison")
    ok = (len(effects)==144 and len(uncertainty)==864 and sum(x["primary"] for x in uncertainty)==2)
    pd.DataFrame(effects).to_csv(out/REPORTS[0], index=False)
    pd.DataFrame(uncertainty).to_csv(out/REPORTS[1], index=False)
    result = dict(status="OK" if ok else "REVIEW", parents=sum(COUNTS.values()), rows=len(ledger),
                  lower_vs_dopt=sum(v["delta_regret"] < -audit.TOL for v in primary.values()),
                  provisional_support=all(v["support"] for v in primary.values()) if ok else None)
    split.write(out/REPORTS[2], dict(**result, study_results=primary, ledger_sha256=before,
        seed=SEED, draws=audit.DRAWS, budgets=list(GRID), policies=list(POLICIES),
        primary="Mean regret across all eight budgets within parent. Robust choice minus greedy D-opt, by study.",
        rule="Both studies require a difference below -1e-7, upper protocol reweighting limit below zero, "
             "and negative equal-protocol and equal-backbone estimates. Secondary comparisons cannot qualify.",
        effects="Rows with integrated=true average all eight budgets. Lower counts refer to regret only. "
                "Averaged random outcomes use 32 independently scored orders. Positive hit changes are favorable.",
        uncertainty="Fixed purchases and predictions. Resample whole clusters with replacement after averaging "
                    "20 layouts per parent. Limits are conditional percentile intervals. Each simultaneous "
                    "band covers eight prefixes for one contrast, endpoint, grouping and study. Omissions "
                    "exclude one evaluation cluster with predictions held fixed. No re-selection.",
        scope="These two studies informed development. Support here cannot establish external generalization. "
              "The exchange comparison is a separate solver sensitivity analysis.",
        sha256={name:split.sha(out/name) for name in REPORTS[:2]}))
    print("B_COMPARE_{status} lower_vs_dopt={lower_vs_dopt}/2 "
          "provisional_support={provisional_support}".format(**result),flush=True)
    return result
