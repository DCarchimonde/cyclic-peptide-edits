"""B109. Reciprocal reference transfer with one shared budget per target study."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import cluster_review as audit
import coverage_challenge as split
import decision_compare as review
import heldout_design as study
import pool_size as pool
import query_design as query
import reference_stability as stress
import ring_context as ring
import ring_context_controls as controls
import source_swap
import support_design as base

ARMS = ("original_raw", "undirected_raw", "original_sign", "undirected_sign", "uniform")
PAIRS = ((1, 0), (3, 2), (0, 4), (1, 4))
BUDGETS = (*review.GRID, None)


def file_hash(path):
    return hashlib.sha256(Path(path).read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def order(donor, target, original):
    """Only menu metadata, identities and the donor structure kernel are visible."""
    m, ids, rows = donor
    q, qids, _ = target
    binary = m["size"].eq(2).to_numpy()
    eligible = binary & ids[2]
    graph, keys = (set().union(*sets) for sets in qids[:2])
    bad = dict(backbone=m.backbone_id.isin(q.backbone_id).to_numpy(),
               graph=np.array([not graph.isdisjoint(x) for x in ids[0]]),
               compound_id=np.array([not keys.isdisjoint(x) for x in ids[1]]))
    clean = eligible & ~np.logical_or.reduce(list(bad.values()))
    cand = np.flatnonzero(clean)
    bb = pd.factorize(m.backbone_id, sort=True)[0]
    counts = dict(parents=len(q), options=int(q["size"].sum()), protocols=q.protocol_id.nunique(),
                  backbones=q.backbone_id.nunique(), donor_parents=len(m), donor_binary=int(binary.sum()),
                  donor_suitable=int(eligible.sum()), excluded=int((eligible & ~clean).sum()),
                  **{"shared_"+k:int((eligible & v).sum()) for k,v in bad.items()},
                  available=len(cand), available_backbones=len(np.unique(bb[cand])))
    if counts["available_backbones"] < 8:
        return None, dict(**counts, status="INSUFFICIENT_POOL")
    a = m.left.to_numpy()[cand]
    cov = query.contrast_kernel(original, a, a+1, a, a+1)
    h = original[:, a] - original[:, a+1]
    positions = stress.determinant(np.arange(len(cand)), bb[cand], (cov, h[a]-h[a+1]))[1]
    chosen = cand[positions]
    paid = m.left.to_numpy()[chosen]
    endpoints = np.column_stack((paid, paid+1)).ravel()
    if (len(set(bb[chosen])) != 8 or not clean[chosen].all()
            or any(len(set(z[endpoints])) != 16 for z in ids[3:5])
            or not keys.isdisjoint(ids[3][endpoints]) or not graph.isdisjoint(ids[4][endpoints])):
        raise ValueError("Unpaid, duplicated or overlapping reference")
    digest = hashlib.sha256(json.dumps(rows[endpoints].tolist(), separators=(",", ":")).encode()).hexdigest()
    return paid, dict(**counts, status="OK", measured_variants=16, order_sha256=digest)


def predict(views, query_rows, paid, differences):
    if np.intersect1d(query_rows, np.r_[paid, paid+1]).size:
        raise ValueError("Purchased target option")
    predictions, errors = [], []
    for d in (differences, np.sign(differences)):
        for g in views:
            estimate = pool.forecasts(g, query_rows, paid[None, :], d[None, :])[:, 0]
            for k in range(1, 9):
                a = paid[:k]
                direct = base.adjust(g, np.zeros((len(g), 1)), query_rows, a, a+1, d[:k])[:, 0]
                errors.append(float(np.max(abs(direct-estimate[:, k-1]))))
            predictions.append(estimate)
    if max(errors) > 1.e-10:
        raise ArithmeticError("A prefix disagrees with its separate solve")
    predictions.append(np.zeros_like(predictions[0]))
    return np.stack(predictions, axis=1), errors


def report(index, donor, name, menus, truth, predictions, scores, bands):
    tag = dict(donor=donor, target=name, parents=len(menus))
    loss, hit = base.outcomes(truth, predictions.reshape(len(truth), -1), menus)
    values = np.stack((loss, hit, loss >= audit.LARGE), axis=-1).reshape(len(menus), len(ARMS), 8, 3)
    per = np.concatenate((values, values.mean(axis=2, keepdims=True)), axis=2)
    if not np.isfinite(per).all():
        raise ArithmeticError("Incomplete scoring")
    for j, arm in enumerate(ARMS):
        for k, budget in enumerate(BUDGETS):
            scores.append(dict(**tag, decoder=arm, budget=budget, integrated=budget is None,
                               **dict(zip(review.ENDPOINTS, per[:, j, k].mean(axis=0), strict=True))))
    grouped = {c:review.weights(menus[c], index, j) for j,c in enumerate(review.CLUSTERS)}
    for a, b in PAIRS:
        tags = [dict(**tag, policy=ARMS[a], control=ARMS[b], budget=cost, integrated=cost is None,
                     primary_pair=(a,b) == (1,0)) for cost in BUDGETS]
        for key, weights in grouped.items():
            review.intervals(tags, per[:, a]-per[:, b], weights, key, bands)


def main(out, threads=1):
    out.mkdir(exist_ok=True, parents=True)
    if (threads < 1 or any(out.iterdir()) or base.SOURCES != review.COUNTS or len(base.SOURCES) != 2
            or base.RIDGE != .25 or pool.K != 8 or review.GRID != tuple(range(2,17,2)) or audit.DRAWS != 5000):
        raise ValueError("Use a fresh directory with archived benchmark settings")
    split.write(out/"plan.json", dict(
        primary="Undirected minus original, raw paired differences, equal mean over eight budgets and target parents.",
        design="One full eligible opposite-study pool. B108 exchange D-opt on original kernel. Zero prior, ridge 0.25.",
        secondary="Same arms with difference signs. Uniform choice gives a no-information reference.",
        conditioning="Target cluster reweighting at a fixed donor order. Both studies used in development.",
        source_blobs=base.ARCHIVE, budgets=review.GRID, arms=ARMS, resamples=audit.DRAWS, seed=review.SEED,
        files_lf={p.name:file_hash(p) for p in [Path(__file__), *(Path(x.__file__) for x in
                       (ring, controls, pool, stress, study, base, review))]}))
    frames, _ = base.frozen_inputs()
    records, offsets, tables = {}, {}, []
    for name, n in base.SOURCES.items():
        f = frames[frames.source == name].reset_index(drop=True)
        m = base.groups(f, n)
        records[name] = m, study.identities(f, m), f.pair_id.to_numpy()
        offsets[name] = sum(map(len, tables))
        tables.append(f)
    both = pd.concat(tables, ignore_index=True)
    menus = pd.concat([v[0] for v in records.values()], ignore_index=True)
    menus["left"] = menus["size"].cumsum()-menus["size"]
    plans, designs, scores, bands, checks = {}, [], [], [], []
    with threadpool_limits(limits=threads):
        x = both[source_swap.STRUCTURE]
        bank, _ = ring.views(x)
        kernels, _, _ = controls.designs(x, menus, 0, bank)
        views = kernels["original"], kernels["undirected"]
        del kernels, bank
        for i, name in enumerate(base.SOURCES):
            donor, = [s for s in base.SOURCES if s != name]
            start = offsets[donor]
            stop = start + len(records[donor][2])
            paid, row = order(records[donor], records[name], views[0][start:stop, start:stop])
            designs.append(dict(donor=donor, target=name, **row))
            if paid is not None:
                plans[name] = (i, donor, start + paid)
        split.write(out/"designs.json", designs)
        y = both.variant_y.to_numpy(float)
        for name, (i, donor, a) in plans.items():
            target_rows = offsets[name] + np.arange(len(records[name][2]))
            predictions, errors = predict(views, target_rows, a, y[a]-y[a+1])
            checks.extend(errors)
            report(i, donor, name, records[name][0], y[target_rows], predictions, scores, bands)
    if (len(checks) != 32*len(plans) or len(scores) != 45*len(plans)
            or len(bands) != 216*len(plans) or sum(r["primary"] for r in bands) != len(plans)):
        raise ValueError("Incomplete directional comparison")
    if scores:
        pd.DataFrame(scores).to_csv(out/"means.csv", index=False, lineterminator="\n")
        pd.DataFrame(bands).to_csv(out/"intervals.csv", index=False, lineterminator="\n")
    status = dict(status="OK" if len(plans) == 2 else "INSUFFICIENT_POOL", directions=len(plans),
                  prefix_checks=len(checks), largest_absolute_error=max(checks, default=None),
                  sha256_lf={p.name:file_hash(p) for p in sorted(out.iterdir())})
    split.write(out/"status.json", status)
    print("B109", status["status"], "directions", len(plans), "checks", len(checks), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()
    main(args.out, args.threads)
