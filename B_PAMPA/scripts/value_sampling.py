"""B98 follow-up. Compare acquisition across two random sampling units."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import cluster_review as audit
import coverage_challenge as split
import decision_compare as review
import heldout_design as study
import source_swap
import support_design as base
import value_factorial as original

SEED = 2026121498
NAMES = (*original.METHODS[:2], "random_pair", "random_backbone")
DECODERS = original.DECODERS[:2]
REPORTS = ("plan.json", "integrated.csv", "contrasts.csv", "status.json")


def uniform_orders(idx, tag, menus, pool, known):
    by_backbone = {}
    bb = menus.backbone_id.to_numpy()
    for p in pool:
        by_backbone.setdefault(bb[p], []).append(p)
    groups = [by_backbone[b] for b in sorted(by_backbone)]
    if len(groups) < study.NBUY:
        raise ValueError("Too few eligible backbones")
    result = {name: known[name] for name in NAMES[:2]}
    for k, label in enumerate(original.STREAMS):
        rng = np.random.default_rng([SEED, idx, tag["rep"], tag["block"], k])
        chosen = rng.permutation(len(groups))[:study.NBUY]
        result[label] = np.array([groups[b][rng.integers(len(groups[b]))] for b in chosen])
    if tuple(result) != original.ORDERS:
        raise ValueError("Unexpected order roster")
    return result


def paired_schedules(idx, name, menus, ids, gram):
    pair = original.freeze(idx, name, menus, ids, gram)
    backbone = []
    for (tag, test, pool), (old, mask, orders) in zip(
            study.layouts(idx, name, menus, ids, []), pair, strict=True):
        if old != tag or not np.array_equal(mask, test):
            raise ValueError("Fold mismatch")
        new = uniform_orders(idx, tag, menus, pool, orders)
        study._checked_orders(menus, test, pool, new, ids, tag)
        backbone.append((tag, test, new))
    return pair, backbone


def comparisons():
    for i in (0, 1):
        for j in (2, 3):
            yield (i, 1), (j, 0)
            yield (i, 0), (j, 0)
            yield (i, 1), (j, 1)
    for decoder in (0, 1):
        yield (3, decoder), (2, decoder)


def summarize(idx, name, menus, values, streams, means, contrasts):
    # values shape [layout, parent, method, observation, budget, endpoint]
    parent = values.mean(axis=(0, 4))
    mcse = [z[:, :2, :, 0].mean(axis=2).std(axis=0, ddof=1)/np.sqrt(len(z)) for z in streams]
    grouping = {k: review.weights(menus[k], idx, i) for i, k in enumerate(review.CLUSTERS)}
    for i, method in enumerate(NAMES):
        for j, decoder in enumerate(DECODERS):
            means.append(dict(target=name, method=method, decoder=decoder,
                              random_regret_mcse=mcse[i-2][j] if i >= 2 else None,
                              **dict(zip(review.ENDPOINTS, parent[:, i, j].mean(axis=0), strict=True))))
    for (i, a), (j, b) in comparisons():
        delta = parent[:, i, a] - parent[:, j, b]
        record = dict(target=name, method=NAMES[i], decoder=DECODERS[a],
                      control=NAMES[j], control_decoder=DECODERS[b], parents=len(menus))
        for end, x in zip(review.ENDPOINTS, delta.mean(axis=0), strict=True):
            record["delta_"+end] = x
        for key, (codes, counts, weights) in grouping.items():
            totals = np.bincount(codes, weights=delta[:, 0], minlength=len(counts))
            draws = (weights @ totals)/(weights @ counts)
            label = key.removesuffix("_id")
            record[label+"_lo"], record[label+"_hi"] = np.quantile(draws, [.025, .975])
            record["equal_"+label] = (totals/counts).mean()
        contrasts.append(record)


def main(out: Path, threads=1):
    out.mkdir(parents=True, exist_ok=True)
    if threads < 1 or any(out.iterdir()):
        raise ValueError("Choose a fresh directory and a positive thread count")
    refdir = base.ROOT/"value_factorial"
    plan = json.loads((refdir/"plan.json").read_bytes())
    expected = pd.read_csv(refdir/"means.csv").set_index(
        ["target", "method", "decoder", "budget"], verify_integrity=True)
    data, _ = base.frozen_inputs()
    store, hashes, means, contrasts = {}, {}, [], []
    checks = 0
    with threadpool_limits(limits=threads):
        for idx, (name, count) in enumerate(base.SOURCES.items()):
            frame = data.loc[data.source.eq(name)].reset_index(drop=True)
            menus = base.groups(frame, count)
            ids = study.identities(frame, menus)
            gram = base.design_matrix(frame[source_swap.STRUCTURE])
            pair, backbone = paired_schedules(idx, name, menus, ids, gram)
            hashes[name] = [original.digest(p) for p in (pair, backbone)]
            if hashes[name][0] != plan["batches"][name]:
                raise ValueError("B98 orders changed")
            store[name] = menus, gram, pair, backbone
            print(f"B98 sampling {name} orders frozen", flush=True)
        split.write(out/"plan.json", dict(
            units=["pair", "backbone"], schedule_hashes=hashes, backbone_seed=SEED,
            threads=threads, draws=audit.DRAWS, cluster_seed=review.SEED,
            factorial_code_sha256_lf=plan["source_sha256_lf"],
            source_sha256_lf=sha256(Path(__file__).read_bytes().replace(b"\r\n", b"\n")).hexdigest()))
        for idx, (name, (menus, gram, pair, backbone)) in enumerate(store.items()):
            y = data.loc[data.source.eq(name), "variant_y"].to_numpy(float)
            ref, pair_streams = original.evaluate(menus, gram, pair, y)
            new, backbone_streams = original.evaluate(menus, gram, backbone, y)
            if not np.array_equal(ref[:, :, :2], new[:, :, :2]):
                raise ValueError("D-opt scores changed when changing only random sampling")
            replay = ref.mean(axis=(0, 1))
            for i, method in enumerate(original.METHODS):
                for j, decoder in enumerate(DECODERS):
                    for k, budget in enumerate(original.GRID):
                        row = expected.loc[(name, method, decoder, budget)]
                        if not np.allclose(row[list(review.ENDPOINTS)].to_numpy(float),
                                           replay[i, j, k], atol=audit.TOL, rtol=0):
                            raise ValueError("B98 baseline replay failed")
                        checks += len(review.ENDPOINTS)
            values = np.concatenate([ref[:, :, :, :2], new[:, :, 2:, :2]], axis=2)
            summarize(idx, name, menus, values, [pair_streams, backbone_streams], means, contrasts)
    if checks != 288 or len(means) != 16 or len(contrasts) != 28:
        raise ValueError("Incomplete B98 follow-up")
    for key, rows in (("integrated", means), ("contrasts", contrasts)):
        pd.DataFrame(rows).to_csv(out/(key+".csv"), index=False, lineterminator="\n")
    result = dict(status="OK", replay=checks, contrasts=len(contrasts),
                  sha256={p: split.sha(out/p) for p in REPORTS[:-1]})
    split.write(out/"status.json", result)
    print(f"B98_SAMPLING_OK replay={checks}/288 contrasts={len(contrasts)}", flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()
    main(args.out, args.threads)
