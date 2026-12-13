"""B110. Heterogeneity of the quantitative B108 fixed-purchase contrast."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import cluster_review as audit
import contrast_precision as prec
import coverage_challenge as split
import decision_compare as review
import pool_factorial as trial
import pool_size as pool
import reference_stability as stress
import support_design as base

PINS = {"means":"8522915bf66633a6b5b143995151c13b5d5fbccbd191212f4a06b73499f5ffaa",
        "contrasts":"41e2e9ea1158cc0420710c4cdf3cb531299d7ecfa5ea32aa94bdfcd3b22b93a4"}
POOLS = ("32", "full")
ARMS = ("undirected_exchange_raw", "original_exchange_raw")


def reference():
    rows = []
    for f,h in PINS.items():
        path = base.ROOT / "pool_factorial" / (f+".csv")
        if prec.hash_file(path) != h:
            raise ValueError("Restore B108 "+f)
        rows.append(pd.read_csv(path, float_precision="round_trip"))
    m,c = rows
    return (m[m.policy.isin(ARMS)].assign(budget=m.budget.fillna(0)).set_index(
              ["target", "available", "policy", "budget"], verify_integrity=True),
            c[c.effect.eq("decoder_exchange")].set_index(["target", "available"], verify_integrity=True))


def lock(idx, name, frame, ref):
    menus, layouts, kernels, orders, _ = trial.prepare(idx, name, frame, ref)
    if stress.digest(orders, layouts) != ref["purchases"]:
        raise ValueError("Changed B108 hash")
    # Use the identical exchange schedules on both decoders, all queried budgets.
    return menus, layouts, kernels, orders[:, np.r_[trial.FOCAL, pool.COUNT-1], 1].copy()


def score(menus, layouts, kernels, orders, y):
    n = len(menus)
    val = np.zeros((n, 2, 2, pool.K))
    sizes, starts = menus["size"].to_numpy(), menus.left.to_numpy()
    visits = np.zeros(n, int)
    for (_, test, _), chosen in zip(layouts, orders, strict=True):
        visits[test] += 1
        view = menus.loc[test].reset_index(drop=True).copy()
        view["left"] = np.cumsum(sizes[test])-sizes[test]
        q = np.flatnonzero(np.repeat(test, sizes))
        left = starts[chosen]
        if np.intersect1d(q, np.r_[left, left+1]).size or left.shape != (17, 8):
            raise ValueError("Paid query or incorrect width")
        for j,g in enumerate(kernels):
            preds = pool.forecasts(g, q, left, y[left]-y[left+1])
            loss, _ = base.outcomes(y[q], preds.reshape(len(q), -1), view)
            loss = loss.reshape(len(view), 17, pool.K)
            val[test, 0, j] += loss[:, :-1].mean(axis=1)
            val[test, 1, j] += loss[:, -1]
    if not np.all(visits == 20) or not np.isfinite(val).all():
        raise ValueError("Incomplete outcomes")
    return val/20


def summarize(idx, name, menus, val, prior, out):
    m,c = prior
    code,counts,w = review.weights(menus.protocol_id, idx, 0)
    labels = pd.factorize(menus.protocol_id, sort=True)[1]
    if not np.array_equal(labels.take(code), menus.protocol_id.to_numpy()):
        raise ValueError("Incorrect grouping")
    for j,available in enumerate(POOLS):
        common = dict(target=name, available=available)
        v = val[:, j]
        combined = np.concatenate([v, v.mean(axis=2, keepdims=True)], axis=2)
        avg = combined.mean(axis=0)
        totals = np.zeros((len(labels), 2, pool.K+1))
        np.add.at(totals, code, combined)
        by_group = totals / counts[:, None, None]
        group_effect = by_group[:, 0]-by_group[:, 1]
        d = totals[:, 0]-totals[:, 1]
        effect = avg[0]-avg[1]
        omitted = (d.sum(0)-d)/(len(menus)-counts[:, None])
        draws = (w @ d)/(w @ counts)[:, None]
        lo,hi = np.quantile(draws, [.025, .975], axis=0)
        radius = np.quantile(np.abs(draws[:, :-1]-effect[:-1]).max(axis=1), .95)
        better = group_effect < -audit.TOL
        worse = group_effect > audit.TOL
        if not np.allclose(np.average(group_effect, axis=0, weights=counts), effect,
                           rtol=0, atol=1.e-12):
            raise ValueError("Different weights")
        for z,key in enumerate(labels):
            out["protocols"].append(dict(**common, protocol=key, parents=int(counts[z]),
                original=by_group[z, 1, -1], mixture=by_group[z, 0, -1],
                delta=group_effect[z, -1], leave_out=omitted[z, -1],
                leave_out_change=omitted[z, -1]-effect[-1],
                budgets_lower=int(better[z, :-1].sum()),
                **{f"delta_at_{cost}":group_effect[z, k] for k,cost in enumerate(review.GRID)}))
        common.update(parents=len(menus), sublibraries=len(labels))
        for k,cost in enumerate((*review.GRID, 0)):
            lower, higher = int(better[:, k].sum()), int(worse[:, k].sum())
            row = dict(**common, original=avg[1, k], mixture=avg[0, k], delta=effect[k],
                       point_lo=lo[k], point_hi=hi[k], lower=lower, higher=higher,
                       tied=len(labels)-lower-higher, not_lower=len(labels)-lower,
                       equal_protocol=group_effect[:, k].mean(),
                       omit_min=omitted[:, k].min(), omit_max=omitted[:, k].max())
            if cost:
                out["budgets"].append(dict(**row, budget=cost, simultaneous_lo=effect[k]-radius,
                                           simultaneous_hi=effect[k]+radius))
            else:
                out["summary"].append(dict(**row, n_budget_lower=int((effect[:-1]<-audit.TOL).sum()),
                       n_point_upper_negative=int((hi[:-1]<0).sum()),
                       n_sim_upper_negative=int((effect[:-1]+radius<0).sum()),
                       sim_radius=radius, median_protocol=np.median(group_effect[:, -1])))
            checks = {arm:(avg[a, k], m.loc[(name, available, arm, cost), "regret"])
                      for a,arm in enumerate(ARMS)}
            if not cost:
                old = c.loc[(name, available)]
                checks.update(delta=(effect[k], old.delta_regret), lower=(lo[k], old.protocol_lo),
                              upper=(hi[k], old.protocol_hi),
                              equal=(group_effect[:, k].mean(), old.protocol_equal))
            for label,(obs,expected) in checks.items():
                out["replay"].append(dict(**common, budget=cost or None, metric=label,
                    observed=obs, archived=expected, match=abs(obs-expected)<1.e-10))


def main(out, threads=1):
    out.mkdir(exist_ok=True, parents=True)
    if (threads < 1 or any(out.iterdir()) or review.CLUSTERS[0] != "protocol_id"
            or audit.DRAWS != 5000 or review.SEED != 2026121357 or base.RIDGE != .25
            or review.GRID != tuple(range(2, 17, 2))):
        raise ValueError("Use fresh output with B108 settings")
    ref = reference()
    hashes, _, _ = trial.references()
    data, _ = base.frozen_inputs()
    split.write(out/"plan.json", dict(
         contrast="Quantitative ring mixture minus original at fixed exchange purchases.",
         availability=POOLS, inputs=base.ARCHIVE, schedules=hashes, B108_sha256_lf=PINS,
         draws=audit.DRAWS, seed=review.SEED,
         bands="Maximum absolute centered deviation over 8 budgets within each study and availability.",
         omission="Remove one query sublibrary from the mean. Do not redesign purchases.",
         code_sha256_lf={p.name:prec.hash_file(p) for p in (Path(__file__), Path(trial.__file__),
             Path(pool.__file__), Path(review.__file__))}))
    results = {key:[] for key in ("protocols", "budgets", "summary", "replay")}
    with threadpool_limits(limits=threads):
        for idx, name in enumerate(base.SOURCES):
            f = data.loc[data.source.eq(name)].reset_index(drop=True)
            bank = lock(idx, name, f, hashes[name])
            v = score(*bank, f.variant_y.to_numpy(float))
            summarize(idx, name, bank[0], v, ref, results)
            print("B110", name, results["summary"][-2:], flush=True)
    if (list(map(len, results.values())) != [110, 32, 4, 88] or
            not all(row["match"] for row in results["replay"])):
        raise ArithmeticError("B108 replay or census failed")
    for f,rows in results.items():
        pd.DataFrame(rows).to_csv(out/(f+".csv"), index=False, lineterminator="\n")
    status = dict(status="OK", matched_hashes=4, replay=len(results["replay"]),
                  sha256_lf={p.name:prec.hash_file(p) for p in sorted(out.iterdir())})
    split.write(out/"status.json", status)
    print("B110_HETEROGENEITY_OK replay=88/88", flush=True)
    return status


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--threads", type=int, default=1)
    args = p.parse_args()
    main(args.out, args.threads)
