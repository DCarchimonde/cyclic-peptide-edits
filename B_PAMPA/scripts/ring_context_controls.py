"""B99b. Retrospective decomposition of the B99 state-channel control."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from sklearn.feature_extraction import DictVectorizer
from sklearn.preprocessing import normalize
from threadpoolctl import threadpool_limits

import cluster_review as audit
import coverage_challenge as split
import decision_compare as review
import heldout_design as study
import ring_context as ring
import source_swap
import support_design as base

SEED = 2026121499
STREAMS = 32
FIXED = ("original", "state_mix", "state_only", "donor_binary", "single_offsets",
         "radius_1", "radius_2", "undirected", "unanchored")
DECODERS = (*FIXED, "permuted")
ORDERS = ("greedy", "exchange")
ARCHIVE = base.ROOT / "ring_context"


def embedding(states, radius=3, sizes=(1, 2), symmetric=False):
    def row(s):
        return {str((i, n, s[i:i+n])): 1. for n in sizes
                for i in range(3-radius, 3+radius+2-n)}
    v = DictVectorizer()
    rows = [row(s) for s in states]
    if symmetric:
        rows += [row(s[::-1]) for s in states]
    x = v.fit_transform(rows)
    if symmetric:
        x = x[:len(states)] + x[len(states):]
    x = normalize(x)
    return (x @ x.T).toarray()


def designs(x, menus, source_index, baseline):
    """No labels or ranking scores enter the control features."""
    if list(x) != source_swap.STRUCTURE:
        raise ValueError("Structural inputs only")
    states = [tuple(t[0] for t in ring.context(Chem.MolFromSmiles(r.parent_smiles), int(r.parent_n_idx)))
              for r in x.itertuples()]
    binary = [tuple(t == "NH" for t in row) for row in states]
    full = baseline["full"]
    state = embedding(states)
    def mix(m):
        return .5*(m+full)
    # An all-ones addition cancels identically in every contrast. It serves as
    # a pure scale control for any equally weighted site-invariant kernel.
    grams = dict(original=full, state_mix=mix(state), state_only=state,
                 donor_binary=mix(embedding(binary)), single_offsets=mix(embedding(states, sizes=(1,))),
                 radius_1=mix(embedding(states, radius=1)), radius_2=mix(embedding(states, radius=2)),
                 undirected=mix(embedding(states, symmetric=True)), unanchored=mix(1.))
    if tuple(grams) != FIXED or not np.allclose(grams["state_mix"], baseline["plus_state"], atol=1e-12, rtol=0):
        raise ValueError("B99 state kernel changed")
    perm = []
    sizes = menus["size"].to_numpy()
    owner = np.repeat(np.arange(len(menus)), sizes)
    for i in range(STREAMS):
        rng = np.random.default_rng([SEED, source_index, i])
        shuffled = np.concatenate([a + rng.permutation(n) for a, n in zip(menus.left, sizes, strict=True)])
        if not np.array_equal(owner[shuffled], owner) or len(np.unique(shuffled)) != len(x):
            raise ValueError("Permutation crossed parents")
        perm.append(shuffled)
    counts = pd.Series(states).value_counts()
    meta = dict(unique_states=len(counts), most_frequent_state_size=int(counts.max()),
                identical_within_parent=sum(len(set(states[a:a+n])) == 1
                    for a, n in zip(menus.left, sizes, strict=True)))
    return grams, np.stack(perm), meta


def predict(grams, perm, q, a, d):
    """Compute each decoding from paid outcomes. All kernels share paid pair indices."""
    n = len(a)
    indices = np.r_[q, a, a+1]
    cross = np.stack([g[np.ix_(indices, a)] - g[np.ix_(indices, a+1)] for g in grams.values()])
    state = grams["state_only"]
    ip = perm[:, indices, None]
    l, r = perm[:, None, a], perm[:, None, a+1]
    placebo = (cross[0] + (state[ip, l] - state[ip, r])) / 2
    h = np.concatenate([cross, placebo])
    matrix = h[:, -2*n:-n] - h[:, -n:] + np.eye(n)*base.RIDGE
    scores = []
    for k in range(1, n+1):
        coef = np.linalg.solve(matrix[:, :k, :k], np.broadcast_to(d[:k, None], (len(h), k, 1)))
        scores.append((h[:, :len(q), :k] @ coef)[:, :, 0].T)
    return np.stack(scores, axis=-1)


def evaluate(grams, perm, menus, y, frozen):
    n = len(menus)
    sizes = menus["size"].to_numpy()
    values = np.full((20, n, 2, len(DECODERS), 8, 3), np.nan)
    streams = np.zeros((2, STREAMS, 8, 3))
    for fold in frozen:
        test = np.asarray(fold["test"])
        rep = fold["rep"]-1
        q = np.flatnonzero(np.repeat(np.isin(np.arange(n), test), sizes))
        view = menus.iloc[test].reset_index(drop=True).copy()
        view["left"] = np.cumsum(sizes[test]) - sizes[test]
        for j, label in enumerate(ORDERS):
            left = menus.left.to_numpy()[fold["orders"][label]]
            if np.intersect1d(q, np.r_[left, left+1]).size or not np.isnan(values[rep, test, j]).all():
                raise ValueError("Query leak or repeated fold")
            pred = predict(grams, perm, q, left, y[left]-y[left+1])
            regret, hit = base.outcomes(y[q], pred.reshape(len(q), -1), view)
            raw = np.stack([regret, hit, regret >= audit.LARGE], axis=-1).reshape(len(test), -1, 8, 3)
            values[rep, test, j, :-1] = raw[:, :len(FIXED)]
            values[rep, test, j, -1] = raw[:, len(FIXED):].mean(axis=1)
            streams[j] += raw[:, len(FIXED):].sum(axis=0)
    streams /= 20*n
    means = values.mean(axis=0)
    if not np.isfinite(means).all() or not np.allclose(means[:, :, -1].mean(axis=0), streams.mean(axis=1)):
        raise ValueError("Incomplete control readout")
    return means, streams


def collect(index, name, menus, means, ref, rows, replays):
    for a, b, arm in ((0, 0, "d_opt_binary"), (1, 0, "d_opt_exchange"), (0, 1, "no_stereo_channel")):
        for i, budget in enumerate(review.GRID):
            for e, metric in enumerate(review.ENDPOINTS):
                prior = ref.loc[(name, arm, budget)][metric]
                current = means[:, a, b, i, e].mean()
                replays.append(dict(target=name, arm=arm, budget=budget, metric=metric,
                                    expected=prior, current=current, match=abs(prior-current) <= audit.TOL))
    groups = {k: review.weights(menus[k], index, i) for i, k in enumerate(review.CLUSTERS)}
    for a, source in enumerate(ORDERS):
        for b, ctrl in [(a, z) for z in range(len(DECODERS)) if z != 1] + [(1-a, 0)]:
            left, right = means[:, a, 1], means[:, b, ctrl]
            delta = left-right
            all_costs = np.concatenate([delta, delta.mean(axis=1, keepdims=True)], axis=1)
            tags = [dict(budget=k, integrated=k is None, primary_pair=False) for k in (*review.GRID, None)]
            for cluster, w in groups.items():
                intervals = []
                review.intervals(tags, all_costs, w, cluster, intervals)
                for row in intervals:
                    if row["integrated"]:
                        j = review.ENDPOINTS.index(row["endpoint"])
                        rows.append(dict(target=name, order=source, decoder="state_mix",
                            control_order=ORDERS[b], control=DECODERS[ctrl], endpoint=row["endpoint"],
                            cluster=cluster, clusters=row["clusters"], mean=left[:, :, j].mean(),
                            control_mean=right[:, :, j].mean(), delta=row["delta"],
                            equal_cluster_delta=row["equal_cluster_delta"],
                            lower=row["reweight_p025"], upper=row["reweight_p975"],
                            omit_min=row["omit_min"], omit_max=row["omit_max"]))


def main(out, threads):
    out.mkdir(parents=True, exist_ok=True)
    if threads < 1 or any(out.iterdir()):
        raise ValueError("Use a positive thread count and a fresh output directory")
    previous = json.loads((ARCHIVE/"ring_status.json").read_bytes())
    def sha(p):
        return hashlib.sha256(p.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
    if (previous["status"] != "OK" or previous["replays"] != 96 or any(
            sha(ARCHIVE/k) != v for k, v in previous["sha256_lf"].items())):
        raise ValueError("B99 archive changed")
    split.write(out/"controls_plan.json", dict(
        scope="Retrospective dissection of the best mean B99 arm. Same two studies.",
        candidate="no_stereo_channel (state_mix)", decoders=DECODERS, orders=ORDERS,
        permutation_seed=SEED, permutations=STREAMS, resamples=audit.DRAWS, seed=review.SEED,
        archive_sha256_lf=sha(ARCHIVE/"ring_status.json"), input_blobs=base.ARCHIVE,
        scripts_sha256_lf={p.name:sha(p) for p in (Path(__file__), Path(ring.__file__))}))
    prior = json.loads((ARCHIVE/"ring_designs.json").read_bytes())
    ref = pd.read_csv(ARCHIVE/"ring_metrics.csv").set_index(["target", "policy", "budget"])
    data, _ = base.frozen_inputs()
    rows, replays, meta, runs = [], [], {}, []
    with threadpool_limits(limits=threads):
        for i, (name, n) in enumerate(base.SOURCES.items()):
            frame = data.loc[data.source.eq(name)].reset_index(drop=True)
            menus = base.groups(frame, n)
            ids = study.identities(frame, menus)
            x = frame[source_swap.STRUCTURE]
            bank, _ = ring.views(x)
            frozen = ring.freeze(bank, menus, ids, i, name)
            raw = json.dumps(frozen, sort_keys=True, separators=(",", ":")).encode()
            if hashlib.sha256(raw).hexdigest() != prior[name]["schedules_sha256"]:
                raise ValueError("Changed B99 schedule")
            grams, perm, meta[name] = designs(x, menus, i, bank)
            means, streams = evaluate(grams, perm, menus, frame.variant_y.to_numpy(float), frozen)
            collect(i, name, menus, means, ref, rows, replays)
            for a, order in enumerate(ORDERS):
                for s, vals in enumerate(streams[a]):
                    runs.append(dict(target=name, order=order, stream=s,
                                     **dict(zip(review.ENDPOINTS, vals.mean(axis=0), strict=True))))
            del grams, bank
            print(f"B99b {name} evaluated {len(frozen)} folds", flush=True)
    if (len(replays) != 144 or not all(r["match"] for r in replays) or
            len(rows) != 2*2*len(DECODERS)*3*2 or len(runs) != 4*STREAMS):
        raise ArithmeticError("Incomplete paired readout")
    for k, table in (("intervals", rows), ("replay", replays), ("permutations", runs)):
        pd.DataFrame(table).to_csv(out/f"controls_{k}.csv", index=False, lineterminator="\n")
    result = dict(status="OK", replays=len(replays), structural_summary=meta,
                  sha256_lf={p.name:sha(p) for p in sorted(out.glob("controls_*"))})
    split.write(out/"controls_status.json", result)
    print("B_RING_CONTROLS_OK replay=144/144", flush=True)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--threads", type=int, default=1)
    a = p.parse_args()
    main(a.out, a.threads)
