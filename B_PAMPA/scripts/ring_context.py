"""B99. Site-centered macrocycle context at a fixed paired measurement cost."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, rdBase
from sklearn.feature_extraction import DictVectorizer
from sklearn.preprocessing import normalize
from threadpoolctl import threadpool_limits

import choice_value as cv
import cluster_review as audit
import coverage_challenge as split
import decision_compare as review
import heldout_design as study
import path_readout as old
import query_design as query
import source_swap
import support_design as base

# purchase kernel/order, readout kernel
ARMS = {
    "ring_decode": ("greedy", "mixed"),
    "d_opt_binary": ("greedy", "full"),
    "d_opt_exchange": ("exchange", "full"),
    "exchange_decode": ("exchange", "mixed"),
    "ring_acquire": ("mixed", "full"),
    "ring_both": ("mixed", "mixed"),
    "ring_only": ("greedy", "context"),
    "no_stereo_channel": ("greedy", "plus_state"),
    "no_state_channel": ("greedy", "plus_stereo"),
}
PRIMARY = "ring_decode"
BASELINES = ("d_opt_binary", "d_opt_exchange")
PAIRS = [(PRIMARY, k) for k in BASELINES] + [
    ("exchange_decode", "d_opt_exchange"), ("ring_acquire", "d_opt_binary"),
    ("ring_both", "d_opt_binary"), ("ring_both", PRIMARY),
    ("ring_only", "d_opt_binary"), (PRIMARY, "no_stereo_channel"),
    (PRIMARY, "no_state_channel")]
OFFSETS = tuple(range(-3, 4))


def chirality(mol, before, atom, after):
    """Tetrahedral parity in the order preceding atom, next atom, branch, H."""
    a = mol.GetAtomWithIdx(atom)
    if a.GetAtomicNum() != 6 or a.GetHybridization() != Chem.HybridizationType.SP3:
        raise ValueError("Unsupported ring carbon")
    if a.GetDegree() == 2 and a.GetTotalNumHs() == 2:
        return 0
    sign = {Chem.ChiralType.CHI_TETRAHEDRAL_CW: 1,
            Chem.ChiralType.CHI_TETRAHEDRAL_CCW: -1}.get(a.GetChiralTag())
    if not sign or a.GetDegree() != 3 or a.GetTotalNumHs() != 1:
        raise ValueError("Unresolved ring orientation")
    idx = [b.GetIdx() for b in a.GetNeighbors()]
    return sign if (idx.index(after) - idx.index(before)) % 3 == 1 else -sign


def context(mol, site):
    """Anchor at NH and follow NH -> saturated carbon -> ... -> carbonyl."""
    rings = [r for r in mol.GetRingInfo().AtomRings() if site in r and len(r) >= 9]
    if len(rings) != 1:
        raise ValueError("Expected one macrocycle at the site")
    ring = rings[0]
    i = ring.index(site)
    ring = ring[i:] + ring[:i]
    if mol.GetAtomWithIdx(ring[1]).GetHybridization() != Chem.HybridizationType.SP3:
        ring = ring[:1] + ring[1:][::-1]
    cuts = [j for j, a in enumerate(ring) if mol.GetAtomWithIdx(a).GetAtomicNum() in (7, 8)]
    if len(cuts) < 6 or cuts[0] != 0:
        raise ValueError("Unrecognized cyclic unit system")
    state, stereo = [], []
    for start, end in zip(cuts, cuts[1:] + [len(ring)], strict=True):
        a = mol.GetAtomWithIdx(ring[start])
        co = mol.GetAtomWithIdx(ring[end - 1])
        if (end - start not in (3, 4) or co.GetAtomicNum() != 6
                or not any(b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(co).GetAtomicNum() == 8
                           for b in co.GetBonds())):
            raise ValueError("Unknown backbone unit")
        if a.GetAtomicNum() == 8:
            state.append("ester")
        elif a.GetTotalNumHs() == 1:
            state.append("NH")
        elif a.IsInRingSize(5):
            state.append("N5")
        else:
            state.append("substituted")
        stereo.append(tuple(chirality(mol, ring[j-1], ring[j], ring[j+1])
                            for j in range(start+1, end-1)))
    if state[0] != "NH" or len(stereo[0]) != 1 or not stereo[0][0]:
        raise ValueError("Unexpected central site")
    anchor = stereo[0][0]
    # Both signs flip together on reflection. Relative orientation is unchanged.
    relative = [tuple(z * anchor for z in row) for row in stereo]
    return tuple((state[k % len(cuts)], relative[k % len(cuts)]) for k in OFFSETS)


def features(tokens, cols):
    keys = [tuple(t[c] for c in cols) for t in tokens]
    # One indicator per offset and per directed adjacent pair.
    return {str((OFFSETS[i], size, tuple(keys[i:i+size]))): 1.
            for size in (1, 2) for i in range(len(keys) + 1 - size)}


def views(structures):
    if list(structures) != source_swap.STRUCTURE:
        raise ValueError("Use only the frozen structural inputs")
    contexts = []
    for row in structures.itertuples():
        mol = Chem.MolFromSmiles(row.parent_smiles)
        site = int(row.parent_n_idx)
        original = context(mol, site)
        # Serialize again starting at the candidate N. Changes both traversal
        # and local bond order while keeping the physical configuration fixed.
        second = Chem.MolFromSmiles(Chem.MolToSmiles(mol, rootedAtAtom=site, canonical=False))
        if context(second, 0) != original:
            raise ValueError("Atom numbering changed the representation")
        contexts.append(original)
    def kernel(cols):
        x = normalize(DictVectorizer().fit_transform([features(t, cols) for t in contexts]))
        return (x @ x.T).toarray()
    state, stereo, joint = (kernel(c) for c in ((0,), (1,), (0, 1)))
    ring = (state + stereo + joint) / 3
    full = base.design_matrix(structures)
    bank = dict(full=full, context=ring, mixed=(ring + full) / 2,
                plus_state=(full + state) / 2, plus_stereo=(full + stereo) / 2)
    for k in bank.values():
        if not np.isfinite(k).all() or not np.allclose(k.diagonal(), 1.):
            raise ValueError("Invalid Gram matrix")
    return bank, dict(options=len(contexts), reserialized=len(contexts),
                      unique_contexts=len(set(contexts)))


def purchase_orders(bank, menus, pool):
    left = menus.left.to_numpy()[pool]
    bb = menus.backbone_id.to_numpy()[pool]
    orders = {}
    for view, key in (("full", "greedy"), ("mixed", "mixed")):
        cov = query.contrast_kernel(bank[view], left, left+1, left, left+1)
        available = np.ones(len(pool), bool)
        remaining = cov.copy()
        selected = []
        for _ in range(study.NBUY):
            j = study._choose(np.diag(remaining), bb, available)
            selected.append(j)
            study._subtract(remaining, j)
        orders[key] = pool[selected]
        if view == "full":
            # Volume exchange needs only the covariance among available pairs.
            world = cv.World(cov + base.RIDGE*np.eye(len(pool)), None, 1.)
            exchanged, _ = cv.exchange((world,), None, bb, selected, volume=True)
            orders["exchange"] = pool[exchanged]
    return orders


def freeze(bank, menus, ids, source_index, name):
    frozen = []
    for tag, test, pool in study.layouts(source_index, name, menus, ids, []):
        orders = purchase_orders(bank, menus, pool)
        bills = study._checked_orders(menus, test, pool, orders, ids, tag)
        if len(bills) != 3 * study.NBUY:
            raise ValueError("Broken cost constraint")
        frozen.append(dict(**tag, test=np.flatnonzero(test).tolist(),
                           orders={k: o.tolist() for k, o in orders.items()}))
    if len(frozen) != 100:
        raise ValueError("Incomplete benchmark")
    return frozen


def predict(bank, menus, q, paid):
    """Only the eight already ordered pairs for each schedule supply responses."""
    zero = np.zeros((len(bank["full"]), 1))
    batch = []
    for order, model in ARMS.values():
        left, diffs = paid[order]
        for cost in review.GRID:
            n = cost // 2
            ids = left[:n]
            batch.append(base.adjust(bank[model], zero, q, ids, ids+1, diffs[:n]))
    return np.concatenate(batch, axis=1)


def evaluate(bank, menus, y, frozen):
    values = np.full((20, len(menus), len(ARMS), 8, 3), np.nan)
    sizes = menus["size"].to_numpy()
    for fold in frozen:
        test = np.asarray(fold["test"])
        rep = fold["rep"] - 1
        view = menus.iloc[test].reset_index(drop=True).copy()
        view["left"] = np.cumsum(sizes[test]) - sizes[test]
        q = np.flatnonzero(np.repeat(np.isin(np.arange(len(menus)), test), sizes))
        paid = {}
        for policy, order in fold["orders"].items():
            left = menus.left.to_numpy()[order]
            if np.intersect1d(q, np.r_[left, left+1]).size:
                raise ValueError("A query response was purchased")
            paid[policy] = left, y[left] - y[left+1]
        forecasts = predict(bank, menus, q, paid)
        regret, hit = base.outcomes(y[q], forecasts, view)
        if not np.isnan(values[rep, test]).all():
            raise ValueError("Repeated query")
        values[rep, test] = np.stack((regret, hit, regret >= audit.LARGE), axis=-1).reshape(
            len(view), len(ARMS), 8, 3)
    if not np.isfinite(values).all():
        raise ValueError("Missing query")
    return values


def compare(index, name, menus, values, ref, rows, bands, replay):
    weights = {c: review.weights(menus[c], index, i) for i, c in enumerate(review.CLUSTERS)}
    means = values.mean(axis=0)
    per = np.concatenate([means, means.mean(axis=2, keepdims=True)], axis=2)
    overall = per.mean(axis=0)
    for a, arm in enumerate(ARMS):
        for b, cost in enumerate((*review.GRID, None)):
            row = dict(target=name, policy=arm, budget=cost, integrated=cost is None, parents=len(menus))
            for j, metric in enumerate(review.ENDPOINTS):
                row[metric] = overall[a, b, j]
                if arm in BASELINES and cost is not None:
                    expected = float(ref.loc[(name, arm, cost)]["control_" + metric])
                    replay.append(dict(target=name, policy=arm, budget=cost, metric=metric,
                                       expected=expected, current=row[metric],
                                       match=abs(expected-row[metric]) <= audit.TOL))
            rows.append(row)
    checks = {}
    for arm, control in PAIRS:
        required = arm == PRIMARY and control in BASELINES
        a, b = list(ARMS).index(arm), list(ARMS).index(control)
        delta = per[:, a] - per[:, b]
        tags = [dict(target=name, policy=arm, control=control, budget=cost, integrated=cost is None,
                     parents=len(menus), primary_pair=required) for cost in (*review.GRID, None)]
        summary = {key: review.intervals(tags, delta, w, key, bands) for key, w in weights.items()}
        if required:
            p, bk = summary["protocol_id"], summary["backbone_id"]
            checks[control] = dict(delta=p["delta"], upper=p["upper"], equal_protocol=p["equal"],
                                   equal_backbone=bk["equal"], support=bool(
                                       p["delta"] < -audit.TOL and p["upper"] < 0 and
                                       max(p["equal"], bk["equal"]) < 0))
    return checks


def main(out, threads):
    out.mkdir(parents=True, exist_ok=True)
    if (threads < 1 or any(out.iterdir()) or audit.DRAWS != 5000 or study.NBUY != 8
            or base.RIDGE != .25 or base.SOURCES != review.COUNTS or audit.TOL != 1.e-7
            or study.REPS != tuple(range(1, 21)) or review.GRID != tuple(range(2, 17, 2))):
        raise ValueError("Use an empty output directory and the original B89 benchmark")
    plan = dict(primary=PRIMARY, controls=BASELINES, arms=ARMS, comparisons=PAIRS,
                endpoint="Equal average of eight regrets per parent and 20 layouts, then mean over parents.",
                rule="Each study-control pair needs delta < -1e-7, negative upper protocol bound "
                     "and negative equal-protocol and equal-backbone changes.",
                code_sha256_lf=hashlib.sha256(Path(__file__).read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
                inputs=base.ARCHIVE, baseline_sha256_lf=old.PIN_LF, ridge=base.RIDGE,
                offsets=OFFSETS, draws=audit.DRAWS, seed=review.SEED, rdkit=rdBase.rdkitVersion,
                numpy=np.__version__, pandas=pd.__version__)
    split.write(out/"ring_plan.json", plan)
    ref = old.load_reference()
    data, _ = base.frozen_inputs()
    checks, stats, rows, bands, replay = {}, {}, [], [], []
    pending = {}
    with threadpool_limits(limits=threads):
        for i, (name, n) in enumerate(base.SOURCES.items()):
            frame = data.loc[data.source.eq(name)].reset_index(drop=True)
            menus = base.groups(frame, n)
            ids = study.identities(frame, menus)
            bank, report = views(frame[source_swap.STRUCTURE])
            schedules = freeze(bank, menus, ids, i, name)
            raw = json.dumps(schedules, sort_keys=True, separators=(",", ":")).encode()
            shared = [len(set(v["orders"]["mixed"]) & set(v["orders"]["greedy"])) for v in schedules]
            stats[name] = dict(**report, folds=len(schedules), mean_shared_pairs=float(np.mean(shared)),
                               schedules_sha256=hashlib.sha256(raw).hexdigest())
            pending[name] = i, frame, menus, bank, raw
            print(f"B99 {name} checked {len(frame)} option graphs, locked 100 folds", flush=True)
        split.write(out/"ring_designs.json", stats)
        for name, (i, frame, menus, bank, raw) in pending.items():
            if stats[name]["schedules_sha256"] != hashlib.sha256(raw).hexdigest():
                raise ValueError("Changed schedule")
            values = evaluate(bank, menus, frame.variant_y.to_numpy(float), json.loads(raw))
            checks[name] = compare(i, name, menus, values, ref, rows, bands, replay)
    if len(replay) != 96 or not all(r["match"] for r in replay):
        raise ArithmeticError("B89 scores did not replay")
    if (len(rows) != 2*len(ARMS)*9 or len(bands) != 2*len(PAIRS)*9*2*3
            or sum(r["primary"] for r in bands) != 4):
        raise ValueError("Incomplete contrasts")
    for file, table in (("metrics", rows), ("intervals", bands), ("replay", replay)):
        pd.DataFrame(table).to_csv(out/("ring_" + file + ".csv"), index=False, lineterminator="\n")
    count = sum(v["support"] for study_checks in checks.values() for v in study_checks.values())
    result = dict(status="OK", parents=sum(base.SOURCES.values()), replays=len(replay),
                  primary_passed=count, internal_support=count == 4, checks=checks,
                  sha256_lf={p.name:hashlib.sha256(p.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
                             for p in sorted(out.glob("ring_*"))})
    split.write(out/"ring_status.json", result)
    print(f"B_RING_CONTEXT_OK replay={len(replay)}/96 passed={count}/4", flush=True)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--threads", type=int, default=1)
    args = p.parse_args()
    main(args.out, args.threads)
