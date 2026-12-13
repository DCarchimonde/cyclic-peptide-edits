"""B108. Does a structural readout gain depend on acquisition and library size?"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import cluster_review as audit
import contrast_precision as prec
import coverage_challenge as split
import decision_compare as review
import pool_size as pool
import reference_stability as stress
import support_design as base

PINS = {"pool_size/plan.json":"007dad171e79ff83f625fffe4bea463fa13b267ff5e69b0f2d6909d312d87c42",
        "pool_size/means.csv":"4de6b3a38e4c75ed7038937f9653bd6bda57af575e56a710046e8dbc1cee1605",
        "state_ablation/strata.csv":"f672235f86fdff73df30ec61ce35ec81d3420c611a29992e65f4fc9f2dbebe11"}
ARMS = ("undirected_exchange_raw", "undirected_random_raw", "original_exchange_raw", "original_random_raw")
EFFECTS = ("decoder_exchange", "decoder_random", "acquisition_undirected", "acquisition_original", "interaction")
MATRIX = np.array([[1,0,-1,0], [0,1,0,-1], [1,-1,0,0], [0,0,1,-1], [1,-1,-1,1]], float)
FOCAL = np.arange(pool.SIZES.index(32), pool.COUNT-1, len(pool.SIZES))


def references():
    for key, expected in PINS.items():
        if prec.hash_file(base.ROOT/key) != expected:
            raise ValueError("Restore "+key)
    b105 = json.loads((base.ROOT/"pool_size/plan.json").read_bytes())
    previous = pd.read_csv(base.ROOT/"pool_size/means.csv", float_precision="round_trip")
    b107 = pd.read_csv(base.ROOT/"state_ablation/strata.csv", float_precision="round_trip")
    return b105["schedules"], previous, b107


def prepare(idx, name, frame, ref):
    menus, ids, layouts, kernels = pool.prepare(idx, name, frame)
    orders, sizes, h = pool.freeze(idx, name, menus, ids, layouts, kernels)
    if ref != dict(purchases=stress.digest(orders, layouts), availability=h):
        raise ValueError("B105 schedule or pool changed")
    bb = pd.factorize(menus.backbone_id, sort=True)[0]
    proto = pd.factorize(menus.protocol_id, sort=True)[0]
    eligible = np.unique(np.concatenate([s for _, _, s in layouts]))
    _, _, top = stress.deletions(idx, bb, proto, eligible, orders[:, -1, :2])
    # Rebuild the preselection availability indicator for the 32-backbone draw.
    available = np.zeros((len(layouts), pool.REPEATS), bool)
    for j, (tag, _, candidates) in enumerate(layouts):
        keys = idx, tag["rep"], tag["block"]
        for b, slot in enumerate(FOCAL):
            rng = np.random.default_rng([pool.SEED, 0, *keys, b])
            active = rng.permutation(np.unique(bb[candidates]))[:32]
            if (not np.isin(bb[orders[j, slot]], active).all()
                    or np.isin(bb[candidates], active).sum() != sizes[j, slot, 1]):
                raise ValueError("Focal pool changed")
            available[j, b] = np.isin(active, top).any()
    uses = np.isin(bb[orders[:, FOCAL, 1]], top).any(axis=-1)
    if (uses & ~available).any():
        raise ValueError("Inconsistent exposure")
    return menus, layouts, kernels, orders, {"available":available, "purchased":uses}


def evaluate(m, layouts, kernels, packed, exposure, y):
    totals = np.zeros((len(m), pool.COUNT, 4, pool.K, 3))
    byfold = np.zeros((len(layouts), len(FOCAL), 4))
    sizes, starts = m["size"].to_numpy(), m.left.to_numpy()
    for f, (_, test, _) in enumerate(layouts):
        view = m.loc[test].reset_index(drop=True).copy()
        view["left"] = np.cumsum(sizes[test])-sizes[test]
        q = np.flatnonzero(np.repeat(test, sizes))
        chosen = packed[f, :, 1:]
        left = starts[chosen.reshape(-1, pool.K)]
        if np.intersect1d(q, np.r_[left, left+1]).size:
            raise ValueError("Query measured")
        for j, gram in enumerate(kernels):
            scores = np.empty((len(view), len(left), pool.K, 3))
            for off in range(0, len(left), 128):
                a = left[off:off+128]
                pred = pool.forecasts(gram, q, a, y[a]-y[a+1])
                loss, hit = base.outcomes(y[q], pred.reshape(len(q), -1), view)
                raw = np.stack((loss, hit, loss >= audit.LARGE), axis=-1)
                scores[:, off:off+len(a)] = raw.reshape(len(view), len(a), pool.K, 3)
            s = scores.reshape(len(view), pool.COUNT, pool.R+1, pool.K, 3)
            for k, val in enumerate((s[:, :, 0], s[:, :, 1:].mean(axis=2))):
                totals[test, :, 2*j+k] += val
                byfold[f, :, 2*j+k] = val[..., 0][:, FOCAL].mean(axis=(0, 2))
            del scores, s
        if (f+1) % 25 == 0:
            print(f"B108 {f+1}/100 folds scored", flush=True)
    counts = np.array([t.sum() for _, t, _ in layouts])
    totals /= 20.
    if (not np.isfinite(totals).all() or not np.allclose(np.average(byfold, axis=0, weights=counts),
            totals[..., 0][:, FOCAL].mean(axis=(0, 3)), atol=1e-12, rtol=0)):
        raise ArithmeticError("Fold denominators differ")
    exposure_rows = []
    for criterion, flag in exposure.items():
        ok = flag.any(1) & (~flag).any(1)
        if not ok.any():
            raise ValueError("No matched folds")
        for present in (False, True):
            use = flag[ok] == present
            fold = np.einsum("fda,fd->fa", byfold[ok], use)/use.sum(1)[:, None]
            means = np.average(fold, axis=0, weights=counts[ok])
            exposure_rows.append(dict(condition=criterion, any_high_use=present, folds=int(ok.sum()),
                fold_draws=int(use.sum()), query_appearances=int(counts[ok].sum()),
                **dict(zip(ARMS, means, strict=True)),**dict(zip(EFFECTS, MATRIX @ means, strict=True))))
    return totals, exposure_rows


def report(idx, name, menus, totals, exposure, previous, prior, output):
    ref = pool.reference()["means"]
    for row in exposure:
        output["exposure"].append(dict(target=name, **row))
    groups = {key:review.weights(menus[key], idx, j) for j, key in enumerate(review.CLUSTERS)}
    for j, size in enumerate((*pool.SIZES, "full")):
        slots = np.arange(j, pool.COUNT-1, len(pool.SIZES)) if size != "full" else np.array([pool.COUNT-1])
        data = totals[:, slots]
        means = data.mean(axis=(0, 1))
        per = data.mean(axis=(1, 3))
        tag = dict(target=name, available=size)
        for a, arm in enumerate(ARMS):
            for k, budget in enumerate((*review.GRID, None)):
                obs = means[a, k] if budget else means[a].mean(axis=0)
                output["means"].append(dict(**tag, policy=arm, budget=budget, integrated=budget is None,
                                           **dict(zip(review.ENDPOINTS, obs, strict=True))))
                check = {}
                if arm == "original_exchange_raw":
                    prev = previous[(previous.target == name) & (previous.available == str(size)) &
                                    (previous.policy == arm) & (previous.budget.fillna(0) == (budget or 0))]
                    if len(prev) != 1:
                        raise ValueError("Missing B105 curve")
                    check["B105"] = prev.iloc[0]
                if size == "full" and budget is None:
                    check["B103"] = ref.loc[name, arm]
                    if a % 2 == 0:
                        earlier = prior[(prior.target == name) & (prior.removed == 0) &
                                        (prior.kernel == arm.split("_")[0]) & (prior.label == "raw")]
                        if len(earlier) != 1:
                            raise ValueError("Missing B107 reference")
                        check["B107"] = earlier.iloc[0]
                for source, row in check.items():
                    for metric, value in zip(review.ENDPOINTS, obs, strict=True):
                        output["replay"].append(dict(**tag, source=source, policy=arm, budget=budget,
                            metric=metric, archived=row[metric], observed=value,
                            match=abs(value-row[metric]) < 1.e-10))
        bydraw = data[..., 0].mean(axis=(0, 3)) @ MATRIX.T
        if not np.allclose(bydraw[:, 0]-bydraw[:, 1], bydraw[:, 2]-bydraw[:, 3], rtol=0, atol=1.e-12):
            raise ArithmeticError("Interaction discrepancy")
        for h, vals in enumerate(bydraw):
            output["draws"].append(dict(**tag, draw=h+1, **dict(zip(EFFECTS, vals, strict=True))))
        for h, effect in enumerate(EFFECTS):
            d = np.einsum("nam,a->nm", per, MATRIX[h])
            if not np.isclose(d[:, 0].mean(), bydraw[:, h].mean(), rtol=0, atol=1.e-12):
                raise ValueError("Inconsistent weighting")
            row = dict(**tag, effect=effect, primary=h == 0 and size == 32,
                       draws=len(slots), lower_draws=int((bydraw[:, h] < -audit.TOL).sum()),
                       draw_min=bydraw[:, h].min(), draw_max=bydraw[:, h].max(),
                       **{"delta_"+key:v for key,v in zip(review.ENDPOINTS, d.mean(axis=0), strict=True)})
            for key, (code, n, w) in groups.items():
                sums = np.bincount(code, weights=d[:, 0])
                coeff = (w @ sums)/(w @ n)
                prefix = key.split("_")[0]
                row[prefix+"_lo"], row[prefix+"_hi"] = np.quantile(coeff, [.025, .975])
                row[prefix+"_equal"] = (sums/n).mean()
            row["support"] = bool(row["delta_regret"] < -audit.TOL and
                                  max(row["protocol_hi"], row["protocol_equal"], row["backbone_equal"]) < 0)
            output["contrasts"].append(row)


def start(out, expected):
    out.mkdir(exist_ok=True, parents=True)
    if any(out.iterdir()) or base.RIDGE != .25 or audit.DRAWS != 5000 or review.SEED != 2026121357:
        raise ValueError("Use fresh output and unchanged B105 settings")
    split.write(out/"plan.json", dict(
        primary="Mean regret of undirected minus original with the identical exchange purchases, 32 available backbones, both studies.",
        rule="All quantitative paired labels. Negative difference below -1e-7, upper protocol limit and equal protocol/backbone means all negative.",
        interaction="Decoder effect under exchange minus decoder effect under random purchases.",
        exposure="Descriptive paired fold means under zero vs some high-use backbones, available or purchased. Restricted to folds with both conditions.",
        arms=ARMS, contrasts=EFFECTS, matrix=MATRIX.tolist(), source_blobs=base.ARCHIVE,
        expected_orders=expected, reference_lf=PINS, reference_b103=pool.PINS,
        code_sha256_lf={p.name:prec.hash_file(p) for p in [Path(__file__),Path(pool.__file__),
                         Path(pool.b103.controls.__file__), Path(stress.__file__)]}))
    return {k:[] for k in ("means", "contrasts", "draws", "exposure", "replay")}


def finish(out, output):
    expected = dict(means=360, contrasts=50, draws=130, exposure=8, replay=306)
    if any(len(output[k]) != n for k,n in expected.items()) or not all(r["match"] for r in output["replay"]):
        raise ValueError("Replay or output mismatch")
    for key, rows in output.items():
        pd.DataFrame(rows).to_csv(out/(key+".csv"), index=False, lineterminator="\n")
    passed = sum(r["support"] for r in output["contrasts"] if r["primary"])
    result = dict(status="OK", replay=len(output["replay"]), matched_design_hashes=4,
                  passed=passed, joint_support=passed == 2,
                  sha256_lf={p.name:prec.hash_file(p) for p in sorted(out.iterdir())})
    split.write(out/"status.json", result)
    print(f"B108_FACTORIAL_OK replay=306/306 primary={passed}/2", flush=True)
    return result


def main(out, threads=1):
    if threads < 1:
        raise ValueError("Positive thread count required")
    ref, previous, prior = references()
    output = start(out, ref)
    data, _ = base.frozen_inputs()
    ready = {}
    with threadpool_limits(limits=threads):
        for idx, name in enumerate(base.SOURCES):
            frame = data.loc[data.source.eq(name)].reset_index(drop=True)
            ready[name] = prepare(idx, name, frame, ref[name])
        for idx, (name, bank) in enumerate(ready.items()):
            y = data.loc[data.source.eq(name), "variant_y"].to_numpy(float)
            totals, exposure = evaluate(*bank, y)
            if stress.digest(bank[3], bank[1]) != ref[name]["purchases"]:
                raise ValueError("Changed schedules")
            report(idx, name, bank[0], totals, exposure, previous, prior, output)
    return finish(out, output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()
    main(args.out, args.threads)
