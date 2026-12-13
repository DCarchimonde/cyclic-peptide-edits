"""B50. Does designing a measurement set for the intended queries help?

Hold out two sublibrary folds simultaneously. The two Trace orders share a
donor pool, budget, kernel and initial scores. Each order is used both on
its intended fold and on the other fold. No results are pooled between fits.
"""
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import cluster_review as audit
import coverage_challenge as split
import heldout_design as study
import source_swap
import support_challenge as controls
import support_design as base

TRACE = "query_trace_binary"
DOPT = "d_opt_binary"
ARMS = ("own", "swapped", "d_opt", "joint")
METRICS = ("regret", "hit", "large_loss")
SEED = 2026121350
BUDGET = 16


def pairs(idx, source, menus, identity):
    plans = study.layouts(idx, source, menus, identity, [])
    folds = {(tag["rep"], tag["block"]): (test, pool) for tag, test, pool in plans}
    if len(plans) != len(folds) or len(folds) != 100:
        raise ValueError("Incomplete sublibrary layouts")
    bb = menus.backbone_id.to_numpy()
    for rep in study.REPS:
        views = [folds[rep, k] for k in range(5)]
        if not np.all(np.sum([t for t, _ in views], axis=0) == 1):
            raise ValueError("Folds do not partition all query parents")
        for a, b in combinations(range(5), 2):
            left, p = views[a]
            right, q = views[b]
            # Each mask's eligible pool already excludes its own protocols,
            # backbones, molecule IDs and stereospecific molecular graphs.
            pool = np.intersect1d(p, q)
            if (left | right)[pool].any():
                raise ValueError("A donor occurs in a query fold")
            count = len(set(bb[pool]))
            diag = dict(target=source, rep=rep, block_a=a, block_b=b,
                        parents_a=int(left.sum()), parents_b=int(right.sum()),
                        query_backbones_in_common=len(set(bb[left]) & set(bb[right])),
                        eligible_binary=len(pool), eligible_backbones=count,
                        enough=count >= study.NBUY)
            yield diag, left, right, pool


def freeze(idx, menus, identity, gram, sim, tasks, bills):
    zeros = np.zeros(len(gram))
    backbones = menus.backbone_id.to_numpy()
    schedules = []
    for i, (record, left, right, pool) in enumerate(tasks, 1):
        tag = {k:record[k] for k in ("target", "rep", "block_a", "block_b")}
        # The existing B28 selector receives no assay outcomes. Only the
        # deterministic Trace and D-opt orders are taken from its output.
        designs = []
        for test in (left, right, left | right):
            rng = np.random.default_rng([SEED, idx, tag["rep"], tag["block_a"], tag["block_b"]])
            designs.append(study.plans(menus, test, pool, gram, zeros, sim, rng))
        dopt = designs[0][DOPT]
        if not all(np.array_equal(dopt, d[DOPT]) for d in designs):
            raise ValueError("D-opt order changed when only the query set changed")
        a, b, joint = (d[TRACE] for d in designs)
        orders = dict(trace_a=a, trace_b=b, d_opt=dopt, joint=joint)
        bills.extend(study._checked_orders(menus, left | right, pool, orders, identity, tag))
        common = len(set(a) & set(b))
        record.update(shared_pairs=common, shared_fraction=common/study.NBUY,
                      shared_backbones=len(set(backbones[a]) & set(backbones[b])),
                      matching_positions=int((a == b).sum()),
                      identical_order=bool(np.array_equal(a, b)),
                      identical_set=common == study.NBUY)
        schedules.append((record, left, right, (a, b, dopt, joint)))
        if i % 50 == 0:
            print(f"B50 {tag['target']} {i}/{len(tasks)} paired designs", flush=True)
    return schedules


def evaluate(menus, schedules, gram, y):
    values = np.zeros((len(study.REPS), len(menus), len(ARMS), len(METRICS)))
    counts = np.zeros(values.shape[:2], dtype=int)
    starts = menus.left.to_numpy()
    sizes = menus["size"].to_numpy()
    prior = np.zeros((len(gram), 1))
    for record, a, b, orders in schedules:
        rep = record["rep"] - 1
        both = a | b
        view = menus.loc[both].reset_index(drop=True).copy()
        view["left"] = np.cumsum(sizes[both]) - sizes[both]
        q = np.flatnonzero(np.repeat(both, sizes))
        fixed = []
        for selected in orders:
            left = starts[selected]
            right = left + 1
            if np.intersect1d(q, np.r_[left, right]).size:
                raise ValueError("A held-out variant enters the update")
            fixed.append(base.adjust(gram, prior, q, left, right, y[left] - y[right]))
        predictions = np.concatenate(fixed, axis=1)
        if record["identical_set"] and not np.allclose(
                predictions[:, 0], predictions[:, 1], atol=1.e-10, rtol=0):
            raise ValueError("Reordering the identical measured pairs altered predictions")
        loss, hit = base.outcomes(y[q], predictions, view)
        raw = np.stack([loss, hit, loss >= audit.LARGE], axis=-1)
        for name, mask, fields in (("a", a, [0, 1, 2, 3]), ("b", b, [1, 0, 2, 3])):
            selected = raw[mask[both]][:, fields, :]
            values[rep, mask] += selected
            counts[rep, mask] += 1
            for j, policy in enumerate(ARMS):
                record[name + "_" + policy + "_regret"] = selected[:, j, 0].mean()
    if not np.all(counts == 4) or not np.isfinite(values).all():
        raise ValueError("Every parent needs four partners in every layout")
    return values / counts[:, :, None, None]


def summarize(idx, source, menus, values, tasks, effects, clusters, local):
    mean = values.mean(axis=0)
    keys = menus[study.KEYS].reset_index(drop=True)
    tab = keys.assign(target=source)
    for i, arm in enumerate(ARMS):
        for j, metric in enumerate(METRICS):
            tab[arm + "_" + metric] = mean[:, i, j]
    local.append(tab)
    weights = {}
    for j, key in enumerate(("protocol_id", "backbone_id")):
        n = keys[key].nunique()
        rng = np.random.default_rng([SEED, idx, j, 1])
        weights[key] = rng.multinomial(n, np.full(n, 1./n), size=audit.DRAWS).astype(float)
    for i, control in enumerate(ARMS[1:], 1):
        tag = dict(target=source, policy="own", control=control, budget=BUDGET,
                   primary=control == "swapped")
        delta = values[:, :, 0] - values[:, :, i]
        d = pd.DataFrame(delta.mean(axis=0), columns=METRICS)
        row = dict(**tag, parents=len(menus), layouts=len(values), fold_pairs=len(tasks),
                   lower_layouts=int((delta[:, :, 0].mean(axis=1) < -audit.TOL).sum()),
                   lower_parents=int(d.regret.lt(-audit.TOL).sum()),
                   higher_parents=int(d.regret.gt(audit.TOL).sum()))
        if control == "swapped":
            row.update(mean_shared_fraction=np.mean([r["shared_fraction"] for r, *_ in tasks]),
                       identical_sets=sum(int(r["identical_set"]) for r, *_ in tasks))
        for j, metric in enumerate(METRICS):
            row["own_" + metric] = mean[:, 0, j].mean()
            row["control_" + metric] = mean[:, i, j].mean()
            row["delta_" + metric] = d[metric].mean()
        effects.append(row)
        for key, draws in weights.items():
            audit.summarize(d, keys[key], draws, dict(**tag, cluster=key), clusters)


def main(out: Path, threads: int):
    if (threads < 1 or tuple(study.REPS) != tuple(range(1, 21)) or study.NBUY * 2 != BUDGET
            or tuple(audit.COLS) != METRICS or split.SEED != 2026121222 or base.RIDGE != .25
            or tuple(base.SOURCES.values()) != (636, 458)):
        raise ValueError("Expected the two B46 studies and original design convention")
    data, _ = base.frozen_inputs()
    records, effects, clusters, ledger, bills, incomplete = [], [], [], [], [], []
    with threadpool_limits(limits=threads):
        for idx, (source, n) in enumerate(base.SOURCES.items()):
            frame = data.loc[data.source.eq(source)].reset_index(drop=True)
            menus = base.groups(frame, n)
            identity = study.identities(frame, menus)
            tasks = list(pairs(idx, source, menus, identity))
            records.extend(r for r, *_ in tasks)
            if len(tasks) != 200:
                raise ValueError("Expected ten fold pairs per layout")
            if any(not r["enough"] for r, *_ in tasks):
                incomplete.append(source)
                print(f"B50 {source} insufficient shared donors, full study withheld", flush=True)
                continue
            gram = base.design_matrix(frame[source_swap.STRUCTURE])
            sim = controls.parent_similarity(frame, menus)
            schedules = freeze(idx, menus, identity, gram, sim, tasks, bills)
            values = evaluate(menus, schedules, gram, frame.variant_y.to_numpy(float))
            summarize(idx, source, menus, values, tasks, effects, clusters, ledger)
            del gram, sim, schedules, values
    pd.DataFrame(records).to_csv(out/"swap_pairs.csv", index=False)
    for name, rows, columns in (("swap_effects.csv", effects, ["target", "control", "delta_regret"]),
                                ("swap_clusters.csv", clusters, ["target", "control", "cluster", "endpoint", "delta"])):
        tab = pd.DataFrame(rows) if rows else pd.DataFrame(columns=columns)
        tab.to_csv(out/name, index=False)
    local = {}
    if ledger:
        for key, table in (("parents", pd.concat(ledger, ignore_index=True)),
                           ("orders", pd.DataFrame(bills))):
            file = "swap_" + key + "_local.csv.gz"
            table.to_csv(out/file, index=False, compression="gzip")
            local[file] = split.sha(out/file)
    ok = (not incomplete and len(records) == 400 and len(effects) == 6 and len(clusters) == 36
          and len(bills) == 400 * 4 * study.NBUY)
    result = dict(status="OK" if ok else "REVIEW", fold_pairs=len(records),
                  feasible=sum(int(r["enough"]) for r in records), withheld=incomplete,
                  complete_studies=len(ledger), parents=sum(map(len, ledger)),
                  lower_vs_swapped=sum(int(r["delta_regret"] < -audit.TOL)
                                       for r in effects if r["primary"]) if ok else None)
    split.write(out/"swap_status.json", dict(**result, seed=SEED, cluster_draws=audit.DRAWS,
        primary="Mean regret of Trace for the intended fold minus Trace for the partner fold.",
        budget="Each alternative fit uses 16 measured variants on eight backbones. No union of purchase sets.",
        controls="D-opt uses the common donor structures. Joint Trace sees both folds as one list of parents.",
        estimates="For each parent, average decisions over four partner folds then 20 layouts. "
                  "Give each parent equal weight. Overlap diagnostics give each unordered fold pair equal weight.",
        limits="Both arms exclude both query folds when filtering the common pool. Only the Trace objective "
               "changes. Folds may share backbones with one another. Reweighting conditions on fixed predictions. "
               "Repeated layouts and directions are dependent. No independent study is added.",
        feasibility="Withhold all effects for a study if any pair has fewer than eight shared donor backbones.",
        local_sha256=local))
    print("B_SWAP_{status} feasible={feasible}/{fold_pairs} lower_vs_swapped={lower_vs_swapped}".format(
        **result), flush=True)
    return result
