"""B46. Does query-aware selection help without learned starting scores?

Freeze all orders before revealing any measurements. A budget counts measured
variants per decision problem. Each random order gets its own fit and choice.
Average losses, hits and large-loss indicators over orders within each fold.
"""
import hashlib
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

ARCHIVE = "b2fcb53a13b7b89bd374aff2e708659456e3b2d007f0788034649f88a502e41b"
TRACE, NEAREST = "query_trace_binary", "query_nearest_binary"
RANDOM = "random_binary"
FIXED = (TRACE, NEAREST, "parent_maxmin_binary", "d_opt_binary")
POLICIES = (*FIXED, RANDOM)
BUDGETS = (4, 8, 16)
METRICS = ("regret", "hit", "large_loss")
STREAMS = 32
SEED = 2026121346
TOL = 1e-7


def reference():
    path = base.ROOT / "reference_review/prior_effects.csv"
    lf = path.read_bytes().replace(b"\r\n", b"\n")
    if ARCHIVE not in {hashlib.sha256(x).hexdigest() for x in (lf, lf.replace(b"\n", b"\r\n"))}:
        raise ValueError("Restore B43 prior_effects.csv in results/reference_review")
    frame = pd.read_csv(path, float_precision="round_trip")
    rows = frame.loc[frame.prior.eq("no_prior") & frame.contrast.eq("update_minus_cold")
                     & frame.policy.isin([TRACE, NEAREST])]
    if len(rows) != 12 or rows.chem_site_informed.any():
        raise ValueError("Expected the 12 structure-only B43 reference rows")
    return rows.set_index(["target", "policy", "budget"], verify_integrity=True)


def random_order(pool, bb, rng):
    # Match the B28 sampling unit. Permute eligible pairs, keeping only the
    # first appearance of each backbone, then use a prefix for smaller budgets.
    order = {}
    for k in rng.permutation(pool):
        order.setdefault(bb[k], k)
        if len(order) == study.NBUY:
            return np.array(list(order.values()), dtype=int)
    raise ValueError("Insufficient distinct calibration backbones")


def schedules(idx, source, menus, identity, gram, sim, bills):
    bb = menus.backbone_id.to_numpy()
    blank = np.zeros(len(gram))
    frozen = []
    for tag, test, pool in study.layouts(idx, source, menus, identity, []):
        key = [idx, tag["rep"], tag["block"]]
        rng = np.random.default_rng([split.SEED, *key, 28])
        plans = study.plans(menus, test, pool, gram, blank, sim, rng)
        orders = {p: plans[p] for p in FIXED}
        for stream in range(STREAMS):
            order_rng = np.random.default_rng([SEED, 0, *key, stream])
            orders[f"random_{stream:02}"] = random_order(pool, bb, order_rng)
        bills.extend(study._checked_orders(menus, test, pool, orders, identity, tag))
        frozen.append((tag, test, tuple(orders.values())))
    if len(frozen) != 100:
        raise ValueError("Incomplete B28 schedules")
    return frozen


def score(source, menus, frozen, gram, y):
    shape = (len(study.REPS), len(menus), len(POLICIES), len(BUDGETS), len(METRICS))
    values = np.full(shape, np.nan)
    seen = np.zeros(shape[:2], dtype=bool)
    totals = np.zeros((STREAMS, len(BUDGETS), len(METRICS)))
    starts = menus.left.to_numpy()
    zero = np.zeros((len(y), 1))
    for i, (tag, test, orders) in enumerate(frozen, 1):
        rep = tag["rep"] - 1
        if seen[rep, test].any() or len(orders) != len(FIXED) + STREAMS:
            raise ValueError("Repeated evaluation or missing purchase order")
        view = menus.loc[test].reset_index(drop=True).copy()
        sizes = view["size"].to_numpy()
        view["left"] = np.cumsum(sizes) - sizes
        q = np.flatnonzero(np.repeat(test, menus["size"].to_numpy()))
        predictions = []
        for chosen in orders:
            for budget in BUDGETS:
                a = starts[chosen[:budget // 2]]
                b = a + 1
                predictions.append(base.adjust(gram, zero, q, a, b, y[a] - y[b]))
        loss, hit = base.outcomes(y[q], np.concatenate(predictions, axis=1), view)
        raw = np.stack([loss, hit, loss >= audit.LARGE], axis=-1)
        raw = raw.reshape(len(view), len(orders), len(BUDGETS), len(METRICS))
        random = raw[:, len(FIXED):]
        totals += random.sum(axis=0)
        values[rep, test] = np.concatenate([raw[:, :len(FIXED)], random.mean(axis=1, keepdims=True)], axis=1)
        seen[rep, test] = True
        if i % 25 == 0:
            print(f"B46 {source} {i}/{len(frozen)} folds, {STREAMS} random streams", flush=True)
    streams = totals / seen.size
    if (not seen.all() or not np.isfinite(values).all()
            or not np.allclose(streams.mean(axis=0), values[:, :, -1].mean(axis=(0, 1)), atol=TOL, rtol=0)):
        raise ValueError("Incomplete or misaligned B46 evaluations")
    return values, streams


def contrasts():
    for budget in BUDGETS:
        for control in POLICIES[1:]:
            yield "same_budget", budget, control, budget
    yield "half_budget", 8, RANDOM, 16
    yield "half_budget", 4, RANDOM, 8
    yield "additional_pairs", 16, TRACE, 8
    yield "additional_pairs", 8, TRACE, 4


def summarize(idx, source, menus, values, streams, ref, effects, clusters, replay, ledger):
    keys = menus[study.KEYS].reset_index(drop=True)
    weights = {}
    for j, key in enumerate(("protocol_id", "backbone_id")):
        n = keys[key].nunique()
        rng = np.random.default_rng([SEED, 1, idx, j])
        weights[key] = rng.multinomial(n, np.full(n, 1. / n), size=audit.DRAWS).astype(float)
    arms = {}
    for p, policy in enumerate(POLICIES):
        for b, budget in enumerate(BUDGETS):
            a = arms[policy, budget] = values[:, :, p, b]
            parent = a.mean(axis=0)
            tab = keys.assign(target=source, policy=policy, budget=budget)
            tab[list(METRICS)] = parent
            ledger.append(tab)
            if policy in (TRACE, NEAREST):
                row = ref.loc[(source, policy, budget)]
                if row.parents != len(keys) or row.layouts != len(a):
                    raise ValueError("Different population or layout count from B43")
                for metric, observed in zip(METRICS, parent.mean(axis=0), strict=True):
                    expected = row["update_" + metric]
                    replay.append(dict(target=source, policy=policy, budget=budget, metric=metric,
                                       observed=observed, expected=expected,
                                       match=bool(np.isclose(observed, expected, atol=TOL, rtol=0))))
    for kind, budget, control, control_budget in contrasts():
        primary = budget == control_budget == 16 and control == RANDOM
        secondary = budget == 8 and control == RANDOM and control_budget == 16
        tag = dict(target=source, policy=TRACE, budget=budget, control=control, control_budget=control_budget,
                   contrast=kind, primary=primary, secondary=secondary)
        a, b = arms[TRACE, budget], arms[control, control_budget]
        diff = a - b
        d = pd.DataFrame(diff.mean(axis=0), columns=METRICS)
        means = {}
        for j, metric in enumerate(METRICS):
            means[metric] = a[:, :, j].mean()
            means["control_" + metric] = b[:, :, j].mean()
            means["delta_" + metric] = d[metric].mean()
        # Conditional simulation error of the mean random policy, separate
        # from the cluster reweighting that holds observed selections fixed.
        mcse = None
        if control == RANDOM:
            losses = streams[:, BUDGETS.index(control_budget), 0]
            mcse = losses.std(ddof=1) / np.sqrt(STREAMS)
        effects.append(dict(**tag, **means, parents=len(keys), layouts=len(a),
                            lower_layouts=int((diff[:, :, 0].mean(axis=1) < -TOL).sum()),
                            lower_parents=int(d.regret.lt(-TOL).sum()),
                            higher_parents=int(d.regret.gt(TOL).sum()), random_regret_mcse=mcse))
        for key, draws in weights.items():
            audit.summarize(d, keys[key], draws, dict(**tag, cluster=key), clusters)


def main(out: Path, threads: int):
    if (threads < 1 or tuple(study.BUDGETS) != BUDGETS or study.NBUY != 8
            or tuple(study.REPS) != tuple(range(1, 21)) or tuple(audit.COLS) != METRICS
            or split.SEED != 2026121222 or base.RIDGE != 0.25):
        raise ValueError("Restore B28 layouts and B43 budget and scoring conventions")
    ref = reference()
    data, _ = base.frozen_inputs()
    effects, clusters, replay, ledger, bills = [], [], [], [], []
    with threadpool_limits(limits=threads):
        for idx, source in enumerate(base.SOURCES):
            frame = data.loc[data.source.eq(source)].reset_index(drop=True)
            menus = base.groups(frame, base.SOURCES[source])
            identity = study.identities(frame, menus)
            gram = base.design_matrix(frame[source_swap.STRUCTURE])
            sim = controls.parent_similarity(frame, menus)
            frozen = schedules(idx, source, menus, identity, gram, sim, bills)
            values, streams = score(source, menus, frozen, gram, frame.variant_y.to_numpy(float))
            summarize(idx, source, menus, values, streams, ref, effects, clusters, replay, ledger)
            del gram, sim, values
    files = ("budget_parents_local.csv.gz", "budget_purchases_local.csv.gz")
    pd.concat(ledger, ignore_index=True).to_csv(out/files[0], index=False, compression="gzip")
    pd.DataFrame(bills).to_csv(out/files[1], index=False, compression="gzip")
    table = pd.DataFrame(effects)
    table.to_csv(out/"budget_effects.csv", index=False)
    pd.DataFrame(clusters).to_csv(out/"budget_clusters.csv", index=False)
    pd.DataFrame(replay).to_csv(out/"budget_replay.csv", index=False)
    checks = sum(int(r["match"]) for r in replay)
    ok = (checks == len(replay) == 36 and len(table) == 32 and len(clusters) == 192
          and table.primary.sum() == table.secondary.sum() == 2
          and len(bills) == 200 * (len(FIXED) + STREAMS) * study.NBUY)
    info = dict(status="OK" if ok else "REVIEW", replay=checks, checks=len(replay),
                folds=200, streams=STREAMS, priors_used=0, primary="Trace16 minus random16",
                secondary="Trace8 minus random16", contrasts=len(table),
                lower_primary=int(table.loc[table.primary, "delta_regret"].lt(-TOL).sum()) if ok else None,
                lower_secondary=int(table.loc[table.secondary, "delta_regret"].lt(-TOL).sum()) if ok else None)
    split.write(out/"budget_status.json", dict(**info, seed=SEED, draws=audit.DRAWS,
        archive_sha256=ARCHIVE, local_sha256={n:split.sha(out/n) for n in files},
        unit="Measured variants per held-out fold. Take 2, 4 or 8 pairs from a fixed order.",
        design="Structural kernel and zero initial scores for all arms. Use the B28 maxmin order. "
               "Shuffle eligible pairs independently 32 times per fold and take one per backbone. "
               "Average random outcomes per parent after computing each stream's decision and loss.",
        direction="Trace minus control. Lower regret and large-loss frequency are favorable. Higher hit is favorable.",
        limits="Conditional reweighting of protocols and backbones after averaging within parent across layouts. "
               "Repeated use of two studies. Equal performance and budget savings require additional evidence."))
    print("B_BUDGET_COMPARE_{status} replay={replay}/{checks} streams={streams} "
          "lower_primary={lower_primary}/2".format(**info), flush=True)
    return info
