"""B101b. Post-readout check of moment transfer under B55 random purchases."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory
import json

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import choice_orders
import coverage_challenge as split
import decision_compare as review
import heldout_design as study
import moment_decoder as d
import query_design
import source_swap
import support_design as base

STREAMS = tuple(f"random_{j:02d}" for j in range(32))


def score(name, parts, entries):
    idx, frame, menus, ix, bank, _ = parts
    g = base.design_matrix(frame[source_swap.STRUCTURE])
    y = frame.variant_y.to_numpy(float)
    sizes = menus["size"].to_numpy()
    owner, u, v, ref, left = ix
    ids = study.identities(frame, menus)
    values = np.full((20, len(menus), len(d.DECODERS), 8, 3), np.nan)
    streams = np.zeros((len(STREAMS), len(d.DECODERS)))
    layouts = study.layouts(idx, name, menus, ids, [])
    for (tag, test, pool), entry in zip(layouts, entries, strict=True):
        orders = {key: np.asarray(entry["orders"][key], int) for key in STREAMS}
        if (len(study._checked_orders(menus, test, pool, orders, ids, tag)) != 8*len(STREAMS) or
                entry["rep"] != tag["rep"] or entry["block"] != tag["block"] or
                entry["test"] != np.flatnonzero(test).tolist()):
            raise ValueError("Changed payment or query layout")
        q = np.flatnonzero(np.repeat(test, sizes))
        local = menus.loc[test].reset_index(drop=True).copy()
        local["left"] = np.cumsum(sizes[test]) - sizes[test]
        use = np.flatnonzero(test[owner])
        a, b = u[use], v[use]
        i, j = np.searchsorted(q, a), np.searchsorted(q, b)
        edge = np.empty((len(i), len(STREAMS), len(d.DECODERS), 8))
        for h, order in enumerate(orders.values()):
            col = np.searchsorted(ref, order)
            first = left[col]
            if not np.array_equal(order, ref[col]) or np.intersect1d(q, np.r_[first, first+1]).size:
                raise ValueError("Reference alignment error")
            H, H0 = np.moveaxis(bank[np.ix_(use, col)], -1, 0)
            C = query_design.contrast_kernel(g, a, b, first, first+1)
            R = query_design.contrast_kernel(g, first, first+1, first, first+1) + base.RIDGE*np.eye(8)
            for k in range(1, 9):
                rows = first[:k]
                paid = y[rows]-y[rows+1]
                edge[:, h, :, k-1] = d.decode(H[:, :k], H0[:, :k], C[:, :k], R[:k, :k], paid)
        pred = d.project(edge.reshape(len(i), -1), i, j, sizes[test])
        loss, hit = base.outcomes(y[q], pred, local)
        stats = np.stack([loss, hit, loss >= d.audit.LARGE], axis=-1).reshape(
            len(local), len(STREAMS), len(d.DECODERS), 8, 3)
        # Average after taking each stream's own recommendation.
        values[tag["rep"]-1, test] = stats.mean(axis=1)
        streams += stats[..., 0].mean(axis=-1).sum(axis=0)
    if not np.isfinite(values).all():
        raise ValueError("Incomplete stream replay")
    return values.mean(axis=0), streams / (20*len(menus))


def main(out, moments, orders, threads):
    out.mkdir(parents=True, exist_ok=True)
    if any(out.iterdir()) or threads < 1:
        raise ValueError("Use an empty directory and positive thread count")
    rows, checks = [], 0
    control = base.ROOT / "value_factorial/means.csv"
    table = pd.read_csv(control).query("method=='random_binary' and not integrated")
    table = table.set_index(["target", "decoder", "budget"], verify_integrity=True)
    with threadpool_limits(limits=threads), TemporaryDirectory() as tmp:
        temp = Path(tmp)
        if orders is None:
            choice_orders.main(temp, threads)
            orders = temp
        if orders.is_dir():
            orders = orders / choice_orders.FROZEN
        banks, source = d.inputs(moments, orders, temp, threads)
        schedules = json.loads(orders.read_bytes())
        for name, parts in banks.items():
            idx, _, menus = parts[:3]
            series, streams = score(name, parts, schedules[name]["folds"])
            for method, key in (("krr", "full"), ("sign_krr", "sign")):
                means = series[:, d.DECODERS.index(method)].mean(axis=0)
                for j, cost in enumerate(review.GRID):
                    expected = table.loc[(name, key, cost), list(review.ENDPOINTS)].to_numpy(float)
                    if not np.allclose(means[j], expected, rtol=0, atol=d.audit.TOL):
                        raise ValueError("B98 replay changed")
                    checks += len(expected)
            per = series[..., 0].mean(axis=-1)
            if not np.allclose(per.mean(axis=0), streams.mean(axis=0), rtol=0, atol=1.e-10):
                raise ArithmeticError("Incorrect stream weights")
            for j, key in enumerate(review.CLUSTERS):
                code, n, w = review.weights(menus[key], idx, j)
                for i, method in enumerate(d.DECODERS[1:], 1):
                    diff = per[:, 0] - per[:, i]
                    z = np.bincount(code, weights=diff)
                    lo, hi = np.quantile((w @ z)/(w @ n), [.025, .975])
                    rows.append(dict(target=name, decoder=d.PRIMARY, control=method, cluster=key,
                                     parents=len(menus), regret=per[:, 0].mean(), control_regret=per[:, i].mean(),
                                     delta=diff.mean(), lower=lo, upper=hi, equal=(z/n).mean(),
                                     paired_mcse=(streams[:, 0]-streams[:, i]).std(ddof=1)/np.sqrt(len(STREAMS))))
            print(f"B101b {name} complete", flush=True)
    if checks != 96 or len(rows) != 24:
        raise ValueError("Incomplete B101b comparisons")
    path = out/"random_contrasts.csv"
    pd.DataFrame(rows).to_csv(path, index=False, lineterminator="\n")
    split.write(out/"random_status.json", dict(
        status="OK", post_readout=True, streams=len(STREAMS), replays=checks, draws=d.audit.DRAWS,
        seed=review.SEED, inputs=source, sha256_lf={p.name: d.lf_sha(p) for p in
                                                (Path(__file__), Path(d.__file__), control, path)}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--moments", type=Path)
    parser.add_argument("--orders", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=1)
    opts = parser.parse_args()
    main(opts.out, opts.moments, opts.orders, opts.threads)
