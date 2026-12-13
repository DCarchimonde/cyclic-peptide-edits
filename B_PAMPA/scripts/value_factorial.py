"""B98. Cross paid reference choice, measured magnitudes and ridge combination."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import platform

import numpy as np
import pandas as pd
from rdkit import rdBase
from threadpoolctl import threadpool_limits

import choice_readout
import choice_value as cv
import cluster_review as audit
import coverage_challenge as split
import decision_compare as review
import heldout_design as study
import paired_budget as prior
import path_readout
import query_design
import source_swap
import support_design as base

GRID = review.GRID
METHODS = ("d_opt_binary", "d_opt_exchange", "random_binary")
DECODERS = ("full", "sign", "diagonal", "diagonal_sign")
STREAMS = tuple(f"random_{k:02}" for k in range(prior.STREAMS))
ORDERS = (*METHODS[:2], *STREAMS)
REPORTS = ("plan.json", "replay.csv", "means.csv", "contrasts.csv", "status.json")


def orders_for_fold(idx, tag, menus, pool, gram):
    """Reproduce B28 greedy and B55 exchange without computing unrelated policies."""
    bb = menus.backbone_id.to_numpy()
    a = menus.left.to_numpy()[pool]
    cov = query_design.contrast_kernel(gram, a, a+1, a, a+1)
    available = np.ones(len(pool), dtype=bool)
    greedy = []
    for _ in range(study.NBUY):
        j = study._choose(np.diag(cov), bb[pool], available)
        greedy.append(j)
        study._subtract(cov, j)
    # B55's volume objective uses only the full reference covariance.
    h = gram[:, a] - gram[:, a+1]
    system = h[a] - h[a+1] + base.RIDGE * np.eye(len(pool))
    world = cv.World(system, np.empty((0, len(pool))), 0.)
    exchange, _ = cv.exchange((world,), np.empty(0), bb[pool], greedy, volume=True)
    orders = {METHODS[0]: pool[greedy], METHODS[1]: pool[exchange]}
    for stream, label in enumerate(STREAMS):
        seed = [prior.SEED, 0, idx, tag["rep"], tag["block"], stream]
        orders[label] = prior.random_order(pool, bb, np.random.default_rng(seed))
    if tuple(orders) != ORDERS:
        raise ValueError("Incomplete schedule")
    return orders


def digest(schedules):
    records = [(tag, np.flatnonzero(test).tolist(), {k: v.tolist() for k, v in orders.items()})
               for tag, test, orders in schedules]
    return sha256(json.dumps(records, sort_keys=True).encode()).hexdigest()


def freeze(idx, name, menus, ids, gram):
    schedules = []
    for tag, test, pool in study.layouts(idx, name, menus, ids, []):
        orders = orders_for_fold(idx, tag, menus, pool, gram)
        bills = study._checked_orders(menus, test, pool, orders, ids, tag)
        if len(bills) != len(ORDERS)*study.NBUY:
            raise ValueError("Incomplete purchase list")
        schedules.append((tag, test, orders))
    if len(schedules) != 100:
        raise ValueError("Incomplete layouts")
    return schedules


def predict(gram, q, left, right, diff):
    """No query responses. Return [option, schedule, decoder, prefix]."""
    n, width = left.shape
    eye = np.eye(width)
    # [schedule, query, paid contrast]
    cross = gram[q[:, None, None], left] - gram[q[:, None, None], right]
    cross = cross.swapaxes(0, 1)
    rows = left[:, :, None]
    neg = right[:, :, None]
    cols = left[:, None, :]
    sub = right[:, None, :]
    system = ((gram[rows, cols]-gram[rows, sub]) - (gram[neg, cols]-gram[neg, sub])
              + base.RIDGE*eye)
    label = np.stack([diff, np.sign(diff)], axis=-1)
    pred = np.empty((n, len(q), len(DECODERS), width))
    for k in range(1, width+1):
        matrix, y = system[:, :k, :k], label[:, :k]
        full = np.linalg.solve(matrix, y)
        diagonal = y / np.diagonal(matrix, axis1=1, axis2=2)[:, :, None]
        pred[:, :, :, k-1] = cross[:, :, :k] @ np.concatenate([full, diagonal], axis=2)
    if not np.allclose(pred[:, :, :2, 0], pred[:, :, 2:, 0], atol=1e-12, rtol=0):
        raise ArithmeticError("A single contrast changed on diagonalization")
    return pred.swapaxes(0, 1)


def evaluate(menus, gram, schedules, y):
    sizes = menus["size"].to_numpy()
    starts = menus.left.to_numpy()
    shape = (len(DECODERS), len(GRID), len(review.ENDPOINTS))
    values = np.full((len(study.REPS), len(menus), len(METHODS), *shape), np.nan)
    streams = np.zeros((len(STREAMS), *shape))
    for i, (tag, test, orders) in enumerate(schedules):
        q = np.flatnonzero(np.repeat(test, sizes))
        view = menus.loc[test].reset_index(drop=True).copy()
        view["left"] = np.cumsum(sizes[test])-sizes[test]
        left = starts[np.stack([orders[k] for k in ORDERS])]
        right = left + 1
        if np.intersect1d(q, np.r_[left, right]).size:
            raise ValueError("Unpaid query in the paid set")
        diff = y[left]-y[right]
        pred = predict(gram, q, left, right, diff)
        if i == 0:
            # Reverse every second pair. Both the coefficients and the label change sign.
            reverse = np.arange(study.NBUY) % 2 == 1
            check = predict(gram, q, np.where(reverse, right, left), np.where(reverse, left, right),
                            np.where(reverse, -diff, diff))
            if not np.allclose(check, pred, atol=1e-11, rtol=0):
                raise ArithmeticError("Orientation changed scores")
        loss, hit = base.outcomes(y[q], pred.reshape(len(q), -1), view)
        readout = np.stack([loss, hit, loss >= audit.LARGE], axis=-1)
        raw = readout.reshape(len(view), len(ORDERS), *shape)
        r = tag["rep"]-1
        if not np.isnan(values[r, test]).all():
            raise ValueError("Repeated query")
        streams += raw[:, 2:].sum(axis=0)
        values[r, test, :2] = raw[:, :2]
        values[r, test, 2] = raw[:, 2:].mean(axis=1)
    streams /= len(study.REPS)*len(menus)
    if not np.isfinite(values).all() or not np.allclose(
            values[:, :, 2].mean(axis=(0, 1)), streams.mean(axis=0), atol=1e-10, rtol=0):
        raise ArithmeticError("Incomplete coverage or random weighting")
    return values, streams


def replay(name, numbers, rows):
    transport, curve = path_readout.load_reference(), choice_readout.reference()
    for i, method in enumerate(METHODS):
        for j, budget in enumerate(GRID):
            key = (name, method, budget)
            archive = transport.loc[key] if i < 2 else curve.loc[key]
            for z, metric in enumerate(review.ENDPOINTS):
                x = numbers[i, 0, j, z]
                ref = archive[("control_" if i < 2 else "") + metric]
                rows.append(dict(target=name, method=method, budget=budget, endpoint=metric,
                                 archive="B89" if i < 2 else "B51", observed=x, expected=ref,
                                 match=bool(abs(x-ref) <= audit.TOL)))


def grid_mean(x):
    return np.concatenate([x, x.mean(axis=-2, keepdims=True)], axis=-2)


def contrast_set(regret):
    """Keep signs explicit. Every contrast is evaluated within the same parent."""
    for i, method in enumerate(METHODS):
        full, sign, diagonal, diag_sign = regret[:, i].transpose(1, 0, 2)
        yield method, "full_minus_sign", full-sign
        yield method, "full_minus_diagonal", full-diagonal
        yield method, "sign_minus_diagonal_sign", sign-diag_sign
        if i < 2:
            rand = regret[:, 2, 0]
            rand_sign = regret[:, 2, 1]
            yield method, "full_minus_random", full-rand
            yield method, "sign_minus_random_sign", sign-rand_sign
            yield method, "magnitude_interaction", (full-sign)-(rand-rand_sign)
            yield method, "full_minus_random16", full-rand[:, -1:]


def report(idx, name, menus, values, streams, means, contrasts):
    parent = values.mean(axis=0)
    avg = grid_mean(parent.mean(axis=0))
    mcse = grid_mean(streams).std(axis=0, ddof=1)/np.sqrt(len(STREAMS))
    costs = (*GRID, None)
    for i, method in enumerate(METHODS):
        for j, decoder in enumerate(DECODERS):
            for k, cost in enumerate(costs):
                means.append(dict(target=name, method=method, decoder=decoder, budget=cost,
                                  integrated=cost is None, parents=len(menus),
                                  random_regret_mcse=mcse[j, k, 0] if i == 2 else None,
                                  **dict(zip(review.ENDPOINTS, avg[i, j, k], strict=True))))
    grouping = {key: review.weights(menus[key], idx, j) for j, key in enumerate(review.CLUSTERS)}
    decisions, sustained = {}, {}
    for method, contrast, diff in contrast_set(parent[..., 0]):
        per = np.column_stack([diff, diff.mean(axis=1)])
        mean = per.mean(axis=0)
        distributions = {}
        for key, (codes, counts, weights) in grouping.items():
            totals = np.zeros((len(counts), len(costs)))
            np.add.at(totals, codes, per)
            equal = (totals/counts[:, None]).mean(axis=0)
            draws = (weights @ totals)/(weights @ counts)[:, None]
            lo, hi = np.quantile(draws, [.025, .975], axis=0)
            radius = np.quantile(np.max(np.abs(draws[:, :-1]-mean[:-1]), axis=1), .95)
            distributions[key] = equal, lo, hi, radius
        pe, lo, hi, radius = distributions["protocol_id"]
        be, blo, bhi, _ = distributions["backbone_id"]
        for k, cost in enumerate(costs):
            contrasts.append(dict(target=name, method=method, contrast=contrast, budget=cost,
                                  integrated=cost is None, delta_regret=mean[k], equal_protocol=pe[k],
                                  protocol_lo=lo[k], protocol_hi=hi[k], equal_backbone=be[k],
                                  backbone_lo=blo[k], backbone_hi=bhi[k],
                                  protocol_band_lo=None if cost is None else mean[k]-radius,
                                  protocol_band_hi=None if cost is None else mean[k]+radius,
                                  lower_parents=int(np.sum(per[:, k] < -audit.TOL)),
                                  higher_parents=int(np.sum(per[:, k] > audit.TOL))))
        if contrast == "full_minus_random":
            decisions[method] = dict(delta=mean[-1], protocol_lo=lo[-1], protocol_hi=hi[-1],
                equal_protocol=pe[-1], equal_backbone=be[-1],
                supported=bool(mean[-1] < -audit.TOL and hi[-1] < 0 and pe[-1] < 0 and be[-1] < 0))
        if contrast == "full_minus_random16":
            sustained[method] = next((c for k, c in enumerate(GRID)
                                      if np.all(mean[k:-1]+radius < 0)), None)
    return dict(parents=len(menus), backbones=menus.backbone_id.nunique(),
                protocols=menus.protocol_id.nunique(), primary=decisions,
                first_sustained_upper_vs_random16=sustained)


def main(out: Path, threads=1):
    if (threads < 1 or base.SOURCES != review.COUNTS or base.RIDGE != .25 or study.NBUY != 8
            or study.REPS != tuple(range(1, 21)) or GRID != tuple(range(2, 17, 2))
            or prior.STREAMS != 32 or prior.SEED != 2026121346 or split.SEED != 2026121222
            or audit.DRAWS != 5000 or review.SEED != 2026121357):
        raise ValueError("Changed B51 or B89 conventions")
    out.mkdir(exist_ok=True, parents=True)
    if any(out.iterdir()):
        raise ValueError("Use a new output directory")
    frames, _ = base.frozen_inputs()
    bank, replay_rows, means, contrasts, summary = {}, [], [], [], {}
    with threadpool_limits(limits=threads):
        for idx, (name, count) in enumerate(base.SOURCES.items()):
            frame = frames.loc[frames.source.eq(name)].reset_index(drop=True)
            menus = base.groups(frame, count)
            ids = study.identities(frame, menus)
            x = frame[source_swap.STRUCTURE]
            if set(x) != {"pair_id", "parent_smiles", "variant_smiles", "parent_n_idx"}:
                raise ValueError("Structural input columns changed")
            gram = base.design_matrix(x)
            schedules = freeze(idx, name, menus, ids, gram)
            bank[name] = (menus, gram, schedules)
            print(f"B98 {name} schedules frozen", flush=True)
        hashes = {k: digest(v[2]) for k, v in bank.items()}
        split.write(out/"plan.json", dict(
            batches=hashes, input_blobs=base.ARCHIVE, folds_per_study=100,
            random_streams=len(STREAMS), random_seed=prior.SEED, split_seed=split.SEED,
            draws=audit.DRAWS, draw_seed=review.SEED, budgets=GRID, decoders=DECODERS, methods=METHODS,
            primary="Full ridge D-opt vs random, both designs on each study, mean across eight budgets.",
            source_sha256_lf=sha256(Path(__file__).read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
            python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__,
            rdkit=rdBase.rdkitVersion, threads=threads))
        for idx, (name, (menus, gram, schedules)) in enumerate(bank.items()):
            y = frames.loc[frames.source.eq(name), "variant_y"].to_numpy(float)
            values, streams = evaluate(menus, gram, schedules, y)
            if digest(schedules) != hashes[name]:
                raise ValueError("Schedules changed")
            replay(name, values.mean(axis=(0, 1)), replay_rows)
            if not all(r["match"] for r in replay_rows):
                raise ArithmeticError("B51/B89 replay failed")
            summary[name] = report(idx, name, menus, values, streams, means, contrasts)
            print(f"B98 {name} scored", flush=True)
    if len(replay_rows) != 144 or len(contrasts) != 306 or len(means) != 216:
        raise ValueError("Incomplete factorial")
    for filename, rows in (("replay.csv", replay_rows), ("means.csv", means), ("contrasts.csv", contrasts)):
        pd.DataFrame(rows).to_csv(out/filename, index=False, lineterminator="\n")
    passed = sum(r["supported"] for s in summary.values() for r in s["primary"].values())
    result = dict(status="OK", replay=len(replay_rows), passed=passed, joint_support=passed == 4,
                  studies=summary, sha256={f: split.sha(out/f) for f in REPORTS[:-1]})
    split.write(out/"status.json", result)
    print(f"B98_VALUE_OK replay={len(replay_rows)}/144 primary={passed}/4", flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()
    main(args.out, args.threads)
