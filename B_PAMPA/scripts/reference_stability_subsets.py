"""B100 follow-up. Exhaustively remove subsets of eight recurring backbones."""
import argparse
from hashlib import sha256
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import reference_stability as study

PIN = "7a390358fbfaaf0d83062acf4f71377e40e7e43097463773838c49dd43a234b3"
N = 8
SETS = [s for k in range(N+1) for s in combinations(range(N), k)]


def freeze(idx, name, menus, identity, gram):
    layouts = study.study.layouts(idx, name, menus, identity, [])
    bb = pd.factorize(menus.backbone_id, sort=True)[0]
    proto = pd.factorize(menus.protocol_id, sort=True)[0]
    eligible = np.unique(np.concatenate([pool for _, _, pool in layouts]))
    left = menus.left.to_numpy()[eligible]
    ix = np.ix_(eligible, eligible)
    cov = np.zeros((len(menus), len(menus)))
    cov[ix] = study.query.contrast_kernel(gram, left, left+1, left, left+1)
    exchange = np.zeros_like(cov)
    h = gram[:, left] - gram[:, left+1]
    exchange[ix] = h[left] - h[left+1]
    kernels = (cov, exchange)
    intact = np.stack([study.determinant(pool, bb, kernels) for _, _, pool in layouts])
    _, _, top = study.deletions(idx, bb, proto, eligible, intact)
    removed = np.stack([np.isin(bb, top[list(s)]) for s in SETS])
    orders = np.empty((len(layouts), len(SETS), study.R+2, study.K), dtype=np.int16)
    for j, (tag, test, pool) in enumerate(layouts):
        orders[j, :, :2] = study.rerank(pool, bb, kernels, removed, intact[j])
        orders[j, :, 2:] = study.random_plans(idx, tag, pool, bb, removed, np.empty(0, int))
        o = orders[j]
        if (not np.isin(o, pool).all() or removed[np.arange(len(o))[:, None, None], o].any()
                or (np.diff(np.sort(bb[o], axis=-1), axis=-1) == 0).any()):
            raise ValueError("Invalid purchases")
        if (j+1) % 25 == 0:
            print(f"{name} {j+1}/100 schedules", flush=True)
    return layouts, orders, top


def report(name, top, totals, detail, summary, contributions, replay, ref):
    size = np.array([len(s) for s in SETS])
    contains = np.array([[j in s for j in range(N)] for s in SETS])
    # Anchor and eight single backbones, plus the three remaining nested sets.
    masks = [(0, "intact", 0)] + [(j+1, "backbone", int(t)) for j, t in enumerate(top)]
    masks += [(SETS.index(tuple(range(k))), "high_use", k) for k in (2, 4, 8)]
    for j, label in enumerate(("full", "sign")):
        rand = totals[:, 2:, j]
        for i, method in enumerate(study.DOPT):
            d = totals[:, i, j] - rand.mean(axis=1)
            tag = dict(target=name, method=method, decoder=label)
            for pos, kind, index in masks:
                old = ref.loc[(name, method, label, kind, index), "delta"]
                replay.append(abs(old-d[pos]))
            for pos, s in enumerate(SETS):
                detail.append(dict(**tag, ranks="|".join(str(x+1) for x in s) or "none",
                                   k=len(s), delta=d[pos], mcse=rand[pos].std(ddof=1)/np.sqrt(study.R)))
            single = d[1:N+1] - d[0]
            linear = d[0] + contains @ single
            for k in range(N+1):
                subset = size == k
                vals = d[subset]
                summary.append(dict(**tag, k=k, sets=int(subset.sum()), minimum=vals.min(),
                                    average=vals.mean(), maximum=vals.max(),
                                    higher=int((vals > study.audit.TOL).sum()),
                                    lower=int((vals < -study.audit.TOL).sum()),
                                    nonadditivity_mean=(d-linear)[subset].mean()))
            parts = []
            for rank in range(N):
                # Each number of unavailable peers has equal mass in a random removal order.
                result = np.array([d[(size == k+1) & contains[:, rank]].mean()
                                  - d[(size == k) & ~contains[:, rank]].mean() for k in range(N)])
                parts.append(result.mean())
                contributions.append(dict(**tag, rank=rank+1, single=single[rank],
                                          shapley=result.mean(), last=result[-1]))
            if abs(sum(parts) - (d[-1]-d[0])) > 1.e-12:
                raise ArithmeticError("Marginal contributions did not close")


def main(out, threads=1):
    if threads < 1 or N != max(study.TOP) or len(SETS) != 256:
        raise ValueError("Unexpected subset grid")
    out.mkdir(exist_ok=True, parents=True)
    if any(out.iterdir()):
        raise ValueError("Use a fresh folder")
    path = study.base.ROOT / "reference_stability/omissions.csv"
    if sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest() != PIN:
        raise ValueError("Restore the original B100 omission summaries")
    ref = pd.read_csv(path).set_index(["target", "method", "decoder", "scenario", "index"],
                                      verify_integrity=True)
    frames, _ = study.base.frozen_inputs()
    bank, hashes, detail, summary, contributions, replay = {}, {}, [], [], [], []
    with threadpool_limits(limits=threads):
        for i, (name, n) in enumerate(study.base.SOURCES.items()):
            frame = frames.loc[frames.source.eq(name)].reset_index(drop=True)
            m = study.base.groups(frame, n)
            ids = study.study.identities(frame, m)
            gram = study.base.design_matrix(frame[study.source_swap.STRUCTURE])
            layouts, orders, top = freeze(i, name, m, ids, gram)
            hashes[name] = study.digest(orders, layouts)
            bank[name] = m, gram, layouts, orders, top
        study.split.write(out/"plan.json", dict(
            basis="Exploratory response to the joint top-eight reversal in Kelly.",
            subset_size=N, subsets=len(SETS), baseline_lf=PIN, hashes=hashes,
            source_lf={p.name:sha256(p.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
                       for p in (Path(__file__), Path(study.__file__))}))
        for name, (m, gram, layouts, orders, top) in bank.items():
            y = frames.loc[frames.source.eq(name), "variant_y"].to_numpy(float)
            totals = np.zeros((len(SETS), 2+study.R, 2))
            for ix, (_, test, _) in enumerate(layouts):
                loss, _, _ = study.score_orders(m, gram, test, orders[ix], y)
                totals += loss.mean(axis=-1)
            if study.digest(orders, layouts) != hashes[name] or not np.isfinite(totals).all():
                raise ValueError("Invalid outcomes")
            totals /= len(m)*20
            report(name, top, totals, detail, summary, contributions, replay, ref)
    if len(replay) != 96 or max(replay) > 1e-10:
        raise ValueError("B100 delta mismatch")
    for f, values in (("subsets", detail), ("summary", summary), ("marginals", contributions)):
        pd.DataFrame(values).to_csv(out / (f+".csv"), index=False, lineterminator="\n")
    result = dict(status="OK", replay=len(replay), max_error=max(replay),
                  sha256={f.name:study.split.sha(f) for f in sorted(out.iterdir())})
    study.split.write(out/"status.json", result)
    print("B100_SUBSETS_OK replay=96/96", flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()
    main(args.out, args.threads)
