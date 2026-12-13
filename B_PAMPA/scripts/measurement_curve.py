"""B51. Follow the first eight pairs of every fixed B46 acquisition order.

The primary contrast averages paired regret differences over the entire
prespecified grid. The comparison to a single random-16 reference uses the
same cluster draws for all eight prefixes within each study and grouping.
"""
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import cluster_review as audit
import coverage_challenge as split
import heldout_design as study
import paired_budget as design
import source_swap
import support_challenge as controls
import support_design as base

ARCHIVE = "e8aa963dc173bc7f72192087d9e6f6bc934350417e57dd585f4cbea2a95fced3"
GRID = tuple(range(2, 17, 2))
POLICIES = ("query_trace_binary", "query_nearest_binary", "parent_maxmin_binary",
            "d_opt_binary", "random_binary")
SEED = 2026121351
KEYS = ("protocol_id", "backbone_id")
METRICS = ("regret", "hit", "large_loss")


def reference():
    path = base.ROOT / "diagnostic_review/budget_effects.csv"
    lf = path.read_bytes().replace(b"\r\n", b"\n")
    if ARCHIVE not in {hashlib.sha256(s).hexdigest() for s in (lf, lf.replace(b"\n", b"\r\n"))}:
        raise ValueError("Restore B46 budget_effects.csv in results/diagnostic_review")
    frame = pd.read_csv(path, float_precision="round_trip")
    if (len(frame) != 32 or set(frame.target) != set(base.SOURCES)
            or frame.primary.sum() != 2 or not frame.policy.eq(design.TRACE).all()
            or frame.duplicated(["target", "budget", "control", "control_budget"]).any()):
        raise ValueError("Incomplete B46 reference")
    return frame


def evaluate(menus, orders, gram, y, source):
    # Every stream is scored separately before averaging across random orders.
    sizes, left = menus["size"].to_numpy(), menus.left.to_numpy()
    shape = (len(study.REPS), len(menus), len(POLICIES), len(GRID), len(METRICS))
    values = np.full(shape, np.nan)
    totals = np.zeros((design.STREAMS, len(GRID), len(METRICS)))
    zero = np.zeros((len(y), 1))
    k = len(design.FIXED)
    for i, (tag, test, choices) in enumerate(orders, 1):
        rep = tag["rep"] - 1
        if (not np.isnan(values[rep, test]).all() or tag["target"] != source
                or len(choices) != k + design.STREAMS or not test.any()):
            raise ValueError("Unexpected query or purchase order")
        view = menus.loc[test].reset_index(drop=True).copy()
        view["left"] = np.cumsum(sizes[test]) - sizes[test]
        q = np.flatnonzero(np.repeat(test, sizes))
        batch = []
        for order in choices:
            if len(order) != study.NBUY or test[order].any():
                raise ValueError("Invalid frozen order")
            for budget in GRID:
                a = left[order[:budget // 2]]
                b = a + 1
                batch.append(base.adjust(gram, zero, q, a, b, y[a] - y[b]))
        loss, hit = base.outcomes(y[q], np.concatenate(batch, axis=1), view)
        arms = np.stack((loss, hit, loss >= audit.LARGE), axis=-1)
        arms = arms.reshape(len(view), len(choices), len(GRID), len(METRICS))
        totals += arms[:, k:].sum(axis=0)
        values[rep, test] = np.concatenate([arms[:, :k], arms[:, k:].mean(axis=1, keepdims=True)], axis=1)
        if i % 25 == 0:
            print(f"B51 {source} {i}/{len(orders)} folds, 8 prefixes", flush=True)
    streams = totals / (len(study.REPS)*len(menus))
    if (not np.isfinite(values).all() or len(orders) != 100
            or not np.allclose(values[:, :, -1].mean(axis=(0, 1)), streams.mean(axis=0), atol=audit.TOL, rtol=0)):
        raise ValueError("Incomplete B51 evaluation or stream weights")
    return values, streams


def verify(ref, source, means, parents, rows):
    for r in ref.loc[ref.target.eq(source)].itertuples(index=False):
        if r.parents != parents or r.layouts != len(study.REPS):
            raise ValueError("B46 evaluation population changed")
        a = means[0, GRID.index(r.budget)]
        b = means[POLICIES.index(r.control), GRID.index(r.control_budget)]
        for prefix, observed in (("", a), ("control_", b), ("delta_", a-b)):
            for name, value in zip(METRICS, observed, strict=True):
                key = prefix + name
                expected = float(getattr(r, key))
                rows.append(dict(target=source, budget=r.budget, control=r.control,
                                 control_budget=r.control_budget, key=key, observed=value, archived=expected,
                                 primary_row=bool(r.primary), match=bool(abs(expected-value) <= audit.TOL)))


def first_sustained(x):
    # Do not smooth or assume monotonicity in the measurement count.
    return next((cost for i, cost in enumerate(GRID) if np.all(x[i:] <= 0.)), None)


def band(delta, labels, draws, tag, rows):
    frame = pd.DataFrame(delta, columns=GRID)
    groups = frame.groupby(labels, sort=True)
    totals = groups.sum()
    counts = groups.size().reindex(totals.index).to_numpy(float)
    if draws.shape != (audit.DRAWS, len(counts)) or counts.sum() != len(frame):
        raise ValueError("Cluster draw mismatch")
    estimate = draws @ totals.to_numpy(float) / (draws @ counts)[:, None]
    point = delta.mean(axis=0)
    radius = float(np.quantile(np.max(np.abs(estimate-point), axis=1), .95))
    lo, hi = np.quantile(estimate, [.025, .975], axis=0)
    first, upper = first_sustained(point), first_sustained(point+radius)
    for j, budget in enumerate(GRID):
        rows.append(dict(**tag, clusters=len(counts), budget=budget, control=design.RANDOM, control_budget=16,
                         delta_regret=point[j], pointwise_lo=lo[j], pointwise_hi=hi[j],
                         simultaneous_lo=point[j]-radius, simultaneous_hi=point[j]+radius,
                         first_sustained_point=first, first_sustained_upper=upper))
    return first, upper


def report(idx, source, menus, values, streams, ref, tables, ledger):
    per_parent = values.mean(axis=0)
    means = per_parent.mean(axis=0)
    keys = menus[study.KEYS].reset_index(drop=True)
    verify(ref, source, means, len(keys), tables["replay"])
    stream_regret = streams[:, :, 0]
    random_mcse = stream_regret.std(axis=0, ddof=1)/np.sqrt(design.STREAMS)
    average_mcse = float(stream_regret.mean(axis=1).std(ddof=1)/np.sqrt(design.STREAMS))
    for i, policy in enumerate(POLICIES):
        for j, budget in enumerate(GRID):
            table = keys.assign(target=source, policy=policy, budget=budget)
            table[list(METRICS)] = per_parent[:, i, j]
            ledger.append(table)
            tables["values"].append(dict(target=source, policy=policy, budget=budget, parents=len(menus),
                layouts=len(study.REPS), regret=means[i,j,0], hit=means[i,j,1], large_loss=means[i,j,2],
                random_regret_mcse=random_mcse[j] if policy == design.RANDOM else None))
    # One row per parent, each containing an equal-weight mean over prefixes.
    integrated = per_parent.mean(axis=2)
    mean = integrated.mean(axis=0)
    diff = per_parent[:, 0, :, 0] - per_parent[:, -1, -1, 0][:, None]
    result = {}
    for j, key in enumerate(KEYS):
        labels = keys[key]
        n = labels.nunique()
        if n < 2 or labels.isna().any():
            raise ValueError("Incomplete B51 grouping")
        rng = np.random.default_rng([SEED, idx, j])
        draws = rng.multinomial(n, np.full(n, 1./n), size=audit.DRAWS).astype(float)
        tag = dict(target=source, policy=design.TRACE, cluster=key)
        first, upper = band(diff, labels, draws, dict(**tag, parents=len(menus)), tables["bands"])
        result[key] = dict(point=first, simultaneous_upper=upper)
        for k, control in enumerate(POLICIES[1:], 1):
            paired = pd.DataFrame(integrated[:, 0]-integrated[:, k], columns=METRICS)
            records = []
            audit.summarize(paired, labels, draws, dict(**tag, control=control), records)
            for m, row in enumerate(records):
                row.update(trace_mean=mean[0,m], control_mean=mean[k,m],
                           primary=control == design.RANDOM and row["endpoint"] == "regret",
                           random_mcse=average_mcse if control == design.RANDOM and m == 0 else None)
                tables["integrated"].append(row)
    return result


def main(out: Path, threads: int):
    if (threads < 1 or design.POLICIES != POLICIES or design.STREAMS != 32 or design.SEED != 2026121346
            or tuple(audit.COLS) != METRICS or split.SEED != 2026121222 or study.NBUY != 8
            or tuple(study.REPS) != tuple(range(1, 21)) or base.RIDGE != .25):
        raise ValueError("Restore B46 acquisition and scoring definitions")
    ref = reference()
    data, _ = base.frozen_inputs()
    tables = {name:[] for name in ("values", "integrated", "bands", "replay")}
    sustained, ledger = {}, []
    with threadpool_limits(limits=threads):
        for idx, (source, count) in enumerate(base.SOURCES.items()):
            frame = data.loc[data.source.eq(source)].reset_index(drop=True)
            menus = base.groups(frame, count)
            identity = study.identities(frame, menus)
            gram = base.design_matrix(frame[source_swap.STRUCTURE])
            sim = controls.parent_similarity(frame, menus)
            bills = []
            orders = design.schedules(idx, source, menus, identity, gram, sim, bills)
            if len(bills) != 100*(len(design.FIXED)+design.STREAMS)*study.NBUY:
                raise ValueError("Incomplete B46 purchase records")
            del bills
            values, streams = evaluate(menus, orders, gram, frame.variant_y.to_numpy(float), source)
            sustained[source] = report(idx, source, menus, values, streams, ref, tables, ledger)
            del gram, sim, values
    for name, records in tables.items():
        pd.DataFrame(records).to_csv(out/f"curve_{name}.csv", index=False)
    path = out/"curve_parents_local.csv.gz"
    pd.concat(ledger, ignore_index=True).to_csv(path, index=False, compression="gzip")
    matches = sum(int(r["match"]) for r in tables["replay"])
    primary = [r for r in tables["integrated"] if r["primary"] and r["cluster"] == "protocol_id"]
    ok = (matches == len(tables["replay"]) == 288 and len(tables["values"]) == 80
          and len(tables["integrated"]) == 48 and len(tables["bands"]) == 32 and len(primary) == 2)
    result = dict(status="OK" if ok else "REVIEW", folds=200, budgets=list(GRID), streams=design.STREAMS,
                  checks=len(tables["replay"]), replay=matches, first_sustained=sustained if ok else None,
                  lower_integrated=sum(int(x["delta"] < -audit.TOL) for x in primary) if ok else None)
    split.write(out/"curve_status.json", dict(**result, archive_sha256=ARCHIVE, local_sha256=split.sha(path),
        primary="Mean of the eight within-parent regret differences for Trace minus random at equal budgets.",
        order="Use B46 orders unchanged. Average decisions across layouts within each parent, then across parents.",
        bands="Trace minus random16 regret. Within each study and cluster type, one shared set of cluster weights "
              "across all budgets. Radius is the 95th percentile of the maximum absolute shift over eight budgets.",
        threshold="First even budget where the indicated difference or upper band stays nonpositive through 16. "
                  "Null means no sustained crossing. No monotonic smoothing, equivalence or savings claim.",
        limits="Conditional on these two studies, layouts, orders and predictions. Bands omit refitting and policy "
               "selection. Random simulation error is shown separately. Integrated comparator intervals are marginal.",
        seed=SEED, draws=audit.DRAWS))
    print("B_CURVE_{status} replay={replay}/{checks} lower_integrated={lower_integrated}/2".format(
        **result), flush=True)
    return result
