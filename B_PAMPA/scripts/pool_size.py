"""B105. Fixed B103 scoring on nested, uniformly thinned reference libraries."""
import argparse
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import cluster_review as audit
import coverage_challenge as split
import decision_compare as review
import heldout_design as study
import paired_budget as prior
import query_design as query
import reference_context as b103
import reference_stability as stress
import source_swap
import support_design as base

SIZES = (8, 16, 32, 64)
REPEATS, R, K = 16, 32, 8
SEED = 20261214105
ARMS = ("undirected_exchange_sign", "undirected_random_sign", "original_exchange_raw", "original_greedy_raw")
PINS = {"curves": "e33a5e81e0967ec2310ad24b7566cf0b4bf3da553c4513ef1dac06224267c841",
        "means": "3855bd1dbf802e69eb20572d0ebcd003bebeba1525d37e6851816bf1b60ac0a5"}
COUNT = REPEATS*len(SIZES)+1


def reference():
    tables = {}
    for key, expected in PINS.items():
        path = base.ROOT / "reference_context" / (key+".csv")
        if b103.prec.hash_file(path) != expected:
            raise ValueError("Changed B103 "+key)
        tab = pd.read_csv(path, float_precision="round_trip")
        index = ["target", "policy"] + (["cost"] if key == "curves" else [])
        tables[key] = tab.loc[tab.removed.eq(0)].set_index(index, verify_integrity=True)
    return tables


def views(x):
    bank, _ = b103.ring.views(x)
    return bank


def prepare(idx, name, frame):
    menus = base.groups(frame, base.SOURCES[name])
    x = frame[source_swap.STRUCTURE]
    bank, _, _ = b103.controls.designs(x, menus, idx, views(x))
    kernels = (bank["undirected"], bank["original"])
    identity = study.identities(frame, menus)
    layouts = study.layouts(idx, name, menus, identity, [])
    if len(layouts) != 100 or not np.all(np.sum([t for _, t, _ in layouts], axis=0) == 20):
        raise ValueError("Incorrect folds")
    return menus, identity, layouts, kernels


def random_prefixes(pool, bb, seed):
    # Filtering out entire backbones commutes with keeping their first menus.
    ranked = []
    for stream in range(R):
        perm = np.random.default_rng([*seed, stream]).permutation(pool)
        first = np.unique(bb[perm], return_index=True)[1]
        ranked.append(perm[np.sort(first)])
    return np.stack(ranked)


def freeze(idx, name, menus, identity, layouts, kernels):
    _, gram = kernels
    bb = pd.factorize(menus.backbone_id, sort=True)[0]
    eligible = np.unique(np.concatenate([pool for _, _, pool in layouts]))
    a = menus.left.to_numpy()[eligible]
    cov = np.zeros((len(menus), len(menus)))
    exchange = np.zeros_like(cov)
    cov[np.ix_(eligible, eligible)] = query.contrast_kernel(gram, a, a+1, a, a+1)
    h = gram[:, a] - gram[:, a+1]
    exchange[np.ix_(eligible, eligible)] = h[a] - h[a+1]
    packed = np.empty((len(layouts), COUNT, 2+R, K), np.int16)
    sizes = np.empty((len(layouts), COUNT, 2), np.int32)
    registry = sha256()
    for f, (tag, test, pool) in enumerate(layouts):
        key = [idx, tag["rep"], tag["block"]]
        candidates = np.unique(bb[pool])
        if len(candidates) < max(SIZES):
            raise ValueError("Insufficient eligible donor backbones")
        allowed = np.empty((COUNT, len(menus)), bool)
        allowed[:] = False
        allowed[-1, pool] = True
        packed[f, -1, 2:] = random_prefixes(pool, bb, [prior.SEED, 0, *key])[:, :K]
        for b in range(REPEATS):
            order = np.random.default_rng([SEED, 0, *key, b]).permutation(candidates)
            priority = random_prefixes(pool, bb, [SEED, 1, *key, b])
            for t, size in enumerate(SIZES):
                slot = b*len(SIZES)+t
                allowed[slot, pool] = np.isin(bb[pool], order[:size])
                packed[f, slot, 2:] = priority[allowed[slot, priority]].reshape(R, size)[:, :K]
        registry.update(allowed.tobytes())
        for j in range(COUNT):
            clean = np.flatnonzero(allowed[j])
            n = len(np.unique(bb[clean]))
            if j < COUNT-1 and n != SIZES[j % len(SIZES)]:
                raise ValueError("Incorrect reference count")
            sizes[f, j] = n, len(clean)
            packed[f, j, :2] = stress.determinant(clean, bb, (cov, exchange))
        selected = packed[f]
        if (not allowed[np.arange(COUNT)[:, None, None], selected].all()
                or (np.diff(np.sort(bb[selected], axis=-1), axis=-1) == 0).any()
                or test[selected].any()):
            raise ValueError("Incorrect purchase order")
        # Binary menus have distinct variants and unambiguous backbone assignments.
        starts = menus.left.to_numpy()[pool]
        for token in identity[3:5]:
            z = pd.DataFrame(dict(v=np.r_[token[starts], token[starts+1]], b=np.tile(bb[pool], 2)))
            if (token[starts] == token[starts+1]).any() or z.groupby("v").b.nunique().max() > 1:
                raise ValueError("Ambiguous paid endpoint identity")
        if (f+1) % 25 == 0:
            print(f"B105 {name} {f+1}/100 folds locked", flush=True)
    return packed, sizes, registry.hexdigest()


def forecasts(g, q, left, observed):
    """Triangular whitening makes each prefix an exact sum of innovations."""
    a, b = left[:, :, None], left[:, None, :]
    system = (g[a, b] - g[a, b+1]) - (g[a+1, b] - g[a+1, b+1]) + base.RIDGE*np.eye(K)
    # Cholesky factorization respects every leading principal block.
    inv = np.linalg.solve(np.linalg.cholesky(system), np.broadcast_to(np.eye(K), system.shape))
    cross = (g[q[:, None, None], left]-g[q[:, None, None], left+1]).swapaxes(0, 1)
    step = (cross @ inv.swapaxes(1, 2)) * (inv @ observed[:, :, None]).swapaxes(1, 2)
    return np.cumsum(step, axis=2).swapaxes(0, 1)


def evaluate(menus, layouts, kernels, packed, y):
    sizes, starts = menus["size"].to_numpy(), menus.left.to_numpy()
    totals = np.zeros((len(menus), COUNT, len(ARMS), K, 3))
    max_error = 0.
    for f, (_, test, _) in enumerate(layouts):
        view = menus.loc[test].reset_index(drop=True).copy()
        view["left"] = np.cumsum(sizes[test])-sizes[test]
        q = np.flatnonzero(np.repeat(test, sizes))
        for j, gram in enumerate(kernels):
            which = packed[f, :, 1:] if j == 0 else packed[f, :, 1::-1]
            left = starts[which.reshape(-1, K)]
            if np.intersect1d(q, np.r_[left, left+1]).size:
                raise ValueError("Measured query")
            records = np.empty((len(view), len(left), K, 3))
            for off in range(0, len(left), 128):
                a = left[off:off+128]
                d = y[a] - y[a+1]
                if j == 0:
                    d = np.sign(d)
                pred = forecasts(gram, q, a, d)
                if off == 0:
                    zero = np.zeros((len(y), 1))
                    for width in range(1, K+1):
                        ix = a[0, :width]
                        check = base.adjust(gram, zero, q, ix, ix+1, d[0, :width])[:, 0]
                        max_error = max(max_error, np.max(abs(check-pred[:, 0, width-1])))
                loss, hit = base.outcomes(y[q], pred.reshape(len(q), -1), view)
                data = np.stack((loss, hit, loss >= audit.LARGE), axis=-1)
                records[:, off:off+len(a)] = data.reshape(len(view), len(a), K, 3)
            scores = records.reshape(len(view), COUNT, which.shape[1], K, 3)
            if j == 0:
                totals[test, :, 0] += scores[:, :, 0]
                totals[test, :, 1] += scores[:, :, 1:].mean(axis=2)
            else:
                totals[test, :, 2:] += scores
    if not np.isfinite(totals).all() or max_error > 1.e-10:
        raise ArithmeticError("Whitening or score mismatch")
    return totals/20, float(max_error)


def replay(name, full, reference_tables, rows):
    avg = full.mean(axis=0)
    for j, arm in enumerate(ARMS):
        for p, cost in enumerate((*review.GRID, None)):
            if cost is None:
                obs = avg[j].mean(axis=0)
                expected = reference_tables["means"].loc[name, arm]
            else:
                obs = avg[j, p]
                expected = reference_tables["curves"].loc[name, arm, cost]
            for key, value in zip(review.ENDPOINTS, obs, strict=True):
                old = float(expected[key])
                rows.append(dict(target=name, policy=arm, budget=cost, metric=key, archived=old,
                                 current=value, match=abs(value-old) < 1.e-10))
    if not all(r["match"] for r in rows):
        raise ValueError("Full-pool benchmark changed")


def report(idx, name, menus, totals, sizes, means, contrasts, redraws):
    groups = {key: review.weights(menus[key], idx, j) for j, key in enumerate(review.CLUSTERS)}
    for j, pool in enumerate((*SIZES, "full")):
        slots = np.arange(j, COUNT-1, len(SIZES)) if pool != "full" else np.array([COUNT-1])
        width = sizes[:, slots]
        data = totals[:, slots]
        per = data.mean(axis=1)
        draw = data.mean(axis=(0, 3))
        agg = per.mean(axis=0)
        tag = dict(target=name, available=pool, draws=len(slots), parents=len(menus))
        for a, arm in enumerate(ARMS):
            for k, budget in enumerate((*review.GRID, None)):
                v = agg[a].mean(0) if budget is None else agg[a, k]
                means.append(dict(**tag, policy=arm, budget=budget, integrated=budget is None,
                                  backbones_min=width[:, :, 0].min(), backbones_max=width[:, :, 0].max(),
                                  menus_mean=width[:, :, 1].mean(), menus_min=width[:, :, 1].min(),
                                  menus_max=width[:, :, 1].max(), **dict(zip(review.ENDPOINTS, v, strict=True))))
            if a == 0:
                continue
            d = (per[:, 0]-per[:, a]).mean(axis=1)
            change = draw[:, 0, 0] - draw[:, a, 0]
            if not np.isclose(d[:, 0].mean(), change.mean(), atol=1.e-12, rtol=0):
                raise ArithmeticError("Denominators differ")
            for z, v in enumerate(change):
                redraws.append(dict(**tag, draw=z+1, control=arm, candidate_regret=draw[z, 0, 0],
                                    control_regret=draw[z, a, 0], delta_regret=v))
            r = dict(**tag, control=arm, primary=pool == 32 and a == 1,
                     **{"delta_"+key: x for key, x in zip(review.ENDPOINTS, d.mean(0), strict=True)},
                     draws_lower=int((change < -audit.TOL).sum()), draw_min=change.min(),
                     draw_max=change.max(), draw_sd=change.std(ddof=1) if len(change)>1 else None)
            for key, (code, count, w) in groups.items():
                sums = np.bincount(code, weights=d[:, 0])
                draws = (w @ sums)/(w @ count)
                prefix = key.split("_")[0]
                r[prefix+"_lo"], r[prefix+"_hi"] = np.quantile(draws, [.025, .975])
                r[prefix+"_equal"] = (sums/count).mean()
            r["support"] = bool(r["delta_regret"] < -audit.TOL and max(
                r["protocol_hi"], r["protocol_equal"], r["backbone_equal"]) < 0)
            contrasts.append(r)


def main(out, threads=1):
    if (threads < 1 or study.NBUY != K or base.RIDGE != .25 or prior.STREAMS != R
            or review.GRID != tuple(range(2, 17, 2)) or study.REPS != tuple(range(1, 21))
            or prior.SEED != 2026121346 or split.SEED != 2026121222
            or audit.DRAWS != 5000 or review.SEED != 2026121357
            or b103.label(b103.CANDIDATE) != ARMS[0]
            or source_swap.STRUCTURE != ["pair_id", "parent_smiles", "variant_smiles", "parent_n_idx"]):
        raise ValueError("B103 inputs or protocol changed")
    out.mkdir(exist_ok=True, parents=True)
    if any(out.iterdir()):
        raise ValueError("Use a new output directory")
    ref = reference()
    data, _ = base.frozen_inputs()
    ready, locks = {}, {}
    rows, means, contrasts, draws = [], [], [], []
    errors = {}
    with threadpool_limits(limits=threads):
        for i, name in enumerate(base.SOURCES):
            frame = data.loc[data.source.eq(name)].reset_index(drop=True)
            menus, ids, layouts, kernels = prepare(i, name, frame)
            orders, sizes, h = freeze(i, name, menus, ids, layouts, kernels)
            ready[name] = menus, layouts, kernels, orders, sizes
            locks[name] = dict(purchases=stress.digest(orders, layouts), availability=h)
        split.write(out/"plan.json", dict(
            primary="B103 sign exchange minus B103 sign random at 32 uniformly drawn eligible backbones.",
            required="Negative integrated regret below -1e-7, negative upper protocol limit and both negative equal-cluster means, in both studies.",
            schedules=locks, stream_seed=prior.SEED, seed=SEED, repeats=REPEATS, streams=R,
            budgets=review.GRID, sizes=SIZES, arms=ARMS, source_blobs=base.ARCHIVE,
            reference_sha256_lf=PINS, curves="2 to 16 paid variant measurements in each fold",
            code_sha256_lf={p.name: b103.prec.hash_file(p) for p in
                            [Path(__file__), *[Path(m.__file__) for m in
                             (b103, b103.ring, b103.controls, base, study, stress, review, prior)]]}))
        for i, (name, (menus, layouts, kernels, orders, sizes)) in enumerate(ready.items()):
            y = data.loc[data.source.eq(name), "variant_y"].to_numpy(float)
            totals, errors[name] = evaluate(menus, layouts, kernels, orders, y)
            if stress.digest(orders, layouts) != locks[name]["purchases"]:
                raise ValueError("Orders changed")
            replay(name, totals[:, -1], ref, rows)
            report(i, name, menus, totals, sizes, means, contrasts, draws)
            print(f"B105 {name} full pool replayed and all reduced pools scored", flush=True)
    if (len(rows), len(means), len(contrasts), len(draws)) != (216, 360, 30, 390):
        raise ValueError("Incomplete outputs")
    for f, values in (("replay", rows), ("means", means), ("contrasts", contrasts), ("draws", draws)):
        pd.DataFrame(values).to_csv(out/(f+".csv"), index=False, lineterminator="\n")
    passed = sum(row["support"] for row in contrasts if row["primary"])
    result = dict(status="OK", replay=len(rows), passed=passed, joint_support=passed == 2,
                  max_solve_error=errors, purchase_schedules_including_repeats=200*COUNT*(2+R),
                  sha256_lf={f.name: b103.prec.hash_file(f) for f in sorted(out.iterdir())})
    split.write(out/"status.json", result)
    print(f"B105_POOL_OK replay={len(rows)}/216 primary={passed}/2", flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()
    main(args.out, args.threads)
