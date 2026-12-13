"""B103 follow-up. Remove the historical common-prediction filter from eligibility."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from threadpoolctl import threadpool_limits

import cluster_review as audit
import coverage_challenge as split
import decision_compare as review
import heldout_design as study
import ring_context as ring
import ring_context_controls as controls
import source_swap
import support_design as base
import value_factorial as value

SIZES = {"2020_Townsend": 645, "2021_Kelly": 458}
SCHEDULES = ("greedy", "exchange", "random")
DECODERS = ("raw", "sign")
ORIGINAL = tuple("original_"+s+"_"+d for s in SCHEDULES for d in DECODERS)
CANDIDATE = "undirected_exchange_sign"
ARMS = (*ORIGINAL, CANDIDATE, "undirected_random_sign")
COMPARE = [(f"original_{s}_raw", "original_random_raw") for s in SCHEDULES[:2]] + [
    (CANDIDATE, k) for k in ("original_greedy_raw", "original_exchange_raw",
                            "original_exchange_sign", "original_random_raw", "undirected_random_sign")]


def file_hash(path):
    return sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def populations():
    # The historical loader checks the four archive blob IDs including edits.csv.
    historical, _ = base.frozen_inputs()
    raw = pd.read_csv(base.ROOT/"pairs/edits.csv")
    count = raw.groupby("group_id").pair_id.transform("size")
    if not count.eq(raw.n_measured_sites).all() or raw.pair_id.duplicated().any():
        raise ValueError("Incomplete archived menus")
    full = raw[count.ge(2)].sort_values(["source", "group_id", "pair_id"])
    for idx, (name, n) in enumerate(base.SOURCES.items()):
        old = historical.loc[historical.source.eq(name)].reset_index(drop=True)
        frame = full.loc[full.source.eq(name)].reset_index(drop=True)
        prior = base.groups(old, n)
        menus = base.groups(frame, SIZES[name])
        shared = menus.group_id.isin(prior.group_id).to_numpy()
        if (not np.array_equal(menus.group_id[shared], prior.group_id) or
                not np.array_equal(frame.pair_id[np.repeat(shared, menus["size"])], old.pair_id) or
                set(menus.protocol_id) != set(prior.protocol_id) or
                not menus["size"][~shared].eq(2).all()):
            raise ValueError("Historical rows or added population changed")
        ids = study.identities(frame, menus)
        eligible = ids[2]
        if (not eligible[~shared].all() or
                menus.backbone_id[~shared].nunique() != (~shared).sum() or
                set(menus.backbone_id[~shared]) & set(menus.backbone_id[shared])):
            raise ValueError("Added backbone count changed")
        for tokens in ids[:2]:
            before = set().union(*(tokens[i] for i in np.flatnonzero(shared)))
            new = set().union(*(tokens[i] for i in np.flatnonzero(~shared)))
            if before & new:
                raise ValueError("Added menus share structures or IDs with existing menus")
        yield idx, name, old, frame, prior, menus, shared, ids


def promote(schedules, prior, menus, shared):
    # Every old purchase is eligible: its original query fold is intact and every
    # additional parent has already passed disjointness against the full old study.
    lookup = np.flatnonzero(shared)
    promoted = []
    for tag, mask, orders in schedules:
        test = menus.protocol_id.isin(prior.loc[mask, "protocol_id"]).to_numpy()
        mapped = {k: lookup[order] for k, order in orders.items()}
        paid = np.unique(np.stack(list(mapped.values())))
        if (not np.array_equal(test[shared], mask) or test[paid].any() or
                not shared[paid].all() or set(menus.backbone_id[test]) & set(menus.backbone_id[paid])):
            raise ValueError("Legacy purchases crossed an added query")
        promoted.append((tag, test, mapped))
    return promoted


def reselect(idx, fixed, menus, ids, gram):
    """Keep every fixed test assignment and make all legal binary references available."""
    result = []
    for tag, test, _ in fixed:
        pool = (~test) & menus["size"].eq(2).to_numpy() & ids[2]
        for field in ("protocol_id", "backbone_id"):
            pool &= ~menus[field].isin(menus.loc[test, field]).to_numpy()
        for tokens in ids[:2]:
            excluded = set().union(*(tokens[i] for i in np.flatnonzero(test)))
            pool &= np.array([excluded.isdisjoint(g) for g in tokens])
        eligible = np.flatnonzero(pool)
        orders = value.orders_for_fold(idx, tag, menus, eligible, gram)
        study._checked_orders(menus, test, eligible, orders, ids, tag)
        result.append((tag, test, orders))
    return result


def kernels(frame):
    x = frame[source_swap.STRUCTURE]
    original = base.design_matrix(x)
    states = []
    for row in x.itertuples():
        mol = Chem.MolFromSmiles(row.parent_smiles)
        site = int(row.parent_n_idx)
        tokens = ring.context(mol, site)
        check = Chem.MolFromSmiles(Chem.MolToSmiles(mol, rootedAtAtom=site, canonical=False))
        if tokens != ring.context(check, 0):
            raise ArithmeticError("Ring tokens changed with atom numbering")
        states.append(tuple(t[0] for t in tokens))
    return original, (original + controls.embedding(states, symmetric=True))/2


def prepare(archived):
    records, ready, locks = [], {}, {}
    for idx, name, old, frame, prior, menus, shared, ids in populations():
        gram, undirected = kernels(frame)
        old_ids = study.identities(old, prior)
        options = np.flatnonzero(np.repeat(shared, menus["size"]))
        old_gram = gram[np.ix_(options, options)]
        orders = value.freeze(idx, name, prior, old_ids, old_gram)
        if value.digest(orders) != archived[name]:
            raise ValueError("B98 order hash mismatch")
        plans = {"fixed": promote(orders, prior, menus, shared)}
        if not shared.all():
            plans["reselected"] = reselect(idx, plans["fixed"], menus, ids, gram)
            plans["rebuilt"] = value.freeze(idx, name, menus, ids, gram)
        locks[name] = {k: value.digest(v) for k, v in plans.items()}
        for design, folds in plans.items():
            purchases = np.stack([[o[k] for k in value.ORDERS] for _, _, o in folds])
            record = dict(target=name, design=design, historical=int(shared.sum()), all_rankable=len(menus),
                added=int((~shared).sum()), added_protocols=menus.protocol_id[~shared].nunique(),
                added_backbones=menus.backbone_id[~shared].nunique(), options_checked=len(frame))
            for method, subset in zip(SCHEDULES, (purchases[:, 0:1], purchases[:, 1:2], purchases[:, 2:]), strict=True):
                extra = subset[~shared[subset]]
                _, counts = np.unique(extra, return_counts=True)
                record[method+"_orders_with_additions"] = int((~shared[subset]).any(axis=-1).sum())
                record[method+"_distinct_additions"] = len(counts)
                record[method+"_largest_addition_count"] = int(counts.max(initial=0))
            records.append(record)
        ready[name] = idx, frame, menus, shared, gram, undirected, plans
        print(f"Expanded census {name} schedules frozen", flush=True)
    return records, ready, locks


def compare(idx, name, design, subset, menus, per, means, contrasts):
    tag = dict(target=name, design=design, subset=subset, parents=len(menus),
               protocols=menus.protocol_id.nunique(), backbones=menus.backbone_id.nunique())
    estimates = per.mean(axis=2)
    for j, method in enumerate(ARMS):
        means.append(dict(**tag, arm=method, **dict(zip(
            review.ENDPOINTS, estimates[:, j].mean(axis=0), strict=True))))
    groups = {} if subset == "added" else {
        key: review.weights(menus[key], idx, j) for j, key in enumerate(review.CLUSTERS)}
    for method, control in COMPARE:
        delta = estimates[:, ARMS.index(method)] - estimates[:, ARMS.index(control)]
        row = dict(**tag, arm=method, control=control,
                   delta_regret=delta[:, 0].mean(), delta_hit=delta[:, 1].mean(),
                   delta_large_loss=delta[:, 2].mean(),
                   lower=int((delta[:, 0] < -audit.TOL).sum()),
                   higher=int((delta[:, 0] > audit.TOL).sum()))
        for key, (codes, counts, w) in groups.items():
            total = np.bincount(codes, weights=delta[:, 0], minlength=len(counts))
            prefix = key.removesuffix("_id")
            row[prefix+"_lo"], row[prefix+"_hi"] = np.quantile((w @ total)/(w @ counts), [.025, .975])
            row[prefix+"_equal"] = (total/counts).mean()
        contrasts.append(row)


def changes(idx, name, menus, per_design, rows):
    # Each design reuses the same full set of query parents.
    codes, counts, weights = review.weights(menus.protocol_id, idx, 0)
    for before, after in (("fixed", "reselected"), ("reselected", "rebuilt")):
        delta = per_design[after]-per_design[before]
        gap = delta[:, ARMS.index(CANDIDATE)]-delta[:, ARMS.index("original_exchange_raw")]
        for arm, d in zip((*ARMS, "candidate_minus_exchange_gap"),
                          (*delta.T, gap), strict=True):
            totals = np.bincount(codes, weights=d, minlength=len(counts))
            lo, hi = np.quantile((weights@totals)/(weights@counts), [.025, .975])
            rows.append(dict(target=name, before=before, after=after, arm=arm, parents=len(d),
                             change=d.mean(), protocol_lo=lo, protocol_hi=hi,
                             lower=int((d < -audit.TOL).sum()), higher=int((d > audit.TOL).sum())))


def verify(name, per, ref, b103):
    rows = 0
    for i, order in enumerate(value.METHODS):
        for j, decoder in enumerate(value.DECODERS[:2]):
            for k, cost in enumerate(review.GRID):
                old = ref.loc[(name, order, decoder, cost)]
                got = per[:, 2*i+j, k].mean(axis=0)
                if not np.allclose(got, old[list(review.ENDPOINTS)].to_numpy(float), atol=audit.TOL, rtol=0):
                    raise ArithmeticError("Historical controls changed")
                rows += len(got)
    for i, arm in enumerate(ARMS):
        row = b103.loc[(name, 0, arm)]
        if not np.allclose(per[:, i].mean(axis=(0, 1)), row[list(review.ENDPOINTS)].to_numpy(float),
                           atol=audit.TOL, rtol=0):
            raise ArithmeticError("Historical B103 means changed")
    return rows, len(ARMS)*len(review.ENDPOINTS)


def main(out, threads=1):
    out.mkdir(exist_ok=True, parents=True)
    if any(out.iterdir()) or threads < 1:
        raise ValueError("Choose a fresh directory and a positive thread count")
    original = base.ROOT/"value_factorial"
    archived = json.loads((original/"plan.json").read_bytes())["batches"]
    means, contrasts, shifts, checks, bchecks = [], [], [], 0, 0
    with threadpool_limits(limits=threads):
        records, ready, locks = prepare(archived)
        split.write(out/"plan.json", dict(archive_blobs=base.ARCHIVE, schedule_hashes=locks,
            populations=SIZES, inputs="All rankable archived menus within the two B98 studies.",
            fixed="Keep B98 protocol assignments and purchases. Evaluate extra queries in their protocol folds.",
            reselected="Retain fixed assignments and reselect with recovered menus eligible as donors.",
            rebuilt="Recreate layouts and purchases on all rankable menus. Kelly is unchanged.",
            candidate=CANDIDATE, comparisons=COMPARE, draws=audit.DRAWS, seed=review.SEED,
            scripts_sha256_lf={p.name: file_hash(p) for p in (
                Path(__file__), Path(value.__file__), Path(ring.__file__), Path(controls.__file__))}))
        ref = pd.read_csv(original/"means.csv").set_index(
            ["target", "method", "decoder", "budget"], verify_integrity=True)
        b103 = pd.read_csv(base.ROOT/"reference_context/means.csv").set_index(
            ["target", "removed", "policy"], verify_integrity=True)
        for name, (idx, frame, menus, shared, gram, undirected, plans) in ready.items():
            per_design = {}
            y = frame.variant_y.to_numpy(float)
            partitions = {"all": np.ones(len(menus), bool)}
            if not shared.all():
                partitions.update(historical=shared, added=~shared)
            for design, orders in plans.items():
                if value.digest(orders) != locks[name][design]:
                    raise ArithmeticError("Schedule changed")
                raw = value.evaluate(menus, gram, orders, y)[0].mean(axis=0)
                alt = value.evaluate(menus, undirected, orders, y)[0].mean(axis=0)
                per = np.concatenate([raw[:, :, :2].reshape(len(menus), 6, 8, 3), alt[:, 1:, 1]], axis=1)
                if design == "fixed":
                    a, b = verify(name, per[shared], ref, b103)
                    checks += a
                    bchecks += b
                per_design[design] = per[:, :, :, 0].mean(axis=2)
                for subset, mask in partitions.items():
                    compare(idx, name, design, subset, menus.loc[mask], per[mask], means, contrasts)
                print(f"Expanded census {name} {design} complete", flush=True)
            if not shared.all():
                changes(idx, name, menus, per_design, shifts)
    if checks != 288 or bchecks != 48 or len(means) != 80 or len(contrasts) != 70 or len(shifts) != 18:
        raise ValueError("Incomplete census")
    for key, rows in (("coverage", records), ("means", means), ("contrasts", contrasts), ("changes", shifts)):
        pd.DataFrame(rows).to_csv(out/(key+".csv"), index=False, lineterminator="\n")
    split.write(out/"status.json", dict(status="OK", replay_b98=checks, replay_b103=bchecks, parents=sum(SIZES.values()),
                additions=sum(SIZES.values())-sum(base.SOURCES.values()),
                sha256_lf={p.name: file_hash(p) for p in sorted(out.iterdir())}))
    print(f"B103_CENSUS_OK replay={checks+bchecks}/336 parents={sum(SIZES.values())}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()
    main(args.out, args.threads)
