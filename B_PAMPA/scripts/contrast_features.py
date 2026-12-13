"""B47. Which structural features transfer an observed difference to other sites?

The original query Trace design selects eight binary pairs once per fold.
All kernels see those same pairs and start from zero scores. The comparison
therefore isolates the update conditional on a full-kernel acquisition order.
"""
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, rdBase
from rdkit.Chem import rdFingerprintGenerator
from sklearn.feature_extraction import DictVectorizer
from sklearn.preprocessing import normalize
from threadpoolctl import threadpool_limits

import cluster_review as audit
import coverage_challenge as split
import heldout_design as study
import paired_priors as prior
import source_swap
import support_challenge as controls
import support_design as base

PIN = "b2fcb53a13b7b89bd374aff2e708659456e3b2d007f0788034649f88a502e41b"
ARMS = ("full", "product_r3", "change", "site", "no_parent",
        "change_parent", "site_parent", "product_scale_matched")
PRIMARY = "product_r3"
POLICY = "query_trace_binary"
SEED = 2026121347


def reference():
    path = base.ROOT / "reference_review/prior_effects.csv"
    lf = path.read_bytes().replace(b"\r\n", b"\n")
    if PIN not in {hashlib.sha256(s).hexdigest() for s in (lf, lf.replace(b"\n", b"\r\n"))}:
        raise ValueError("Restore B43 prior_effects.csv in results/reference_review")
    df = pd.read_csv(path)
    picked = df.loc[df.policy.eq(POLICY) & df.budget.eq(16) & df.prior.eq("no_prior")
                    & df.contrast.eq("update_minus_cold")].set_index("target", verify_integrity=True)
    if (set(picked.index) != set(base.SOURCES) or not picked.primary.eq(True).all()
            or prior.PRIMARY != (POLICY, 16) or study.NBUY != 8 or base.RIDGE != .25
            or tuple(study.REPS) != tuple(range(1, 21)) or tuple(audit.COLS) != prior.METRICS):
        raise ValueError("B43 design changed")
    return picked


def cosine(rows):
    # The sparse dictionary maps feature IDs to columns without frequency scaling.
    matrix = DictVectorizer().fit_transform([{str(k): v for k, v in d.items()} for d in rows])
    x = normalize(matrix)
    return (x @ x.T).toarray()


def kernels(structures, full):
    parent = rdFingerprintGenerator.GetMorganGenerator(radius=2, includeChirality=True)
    whole = rdFingerprintGenerator.GetMorganGenerator(radius=3, includeChirality=True)
    site = rdFingerprintGenerator.GetMorganGenerator(radius=6, includeChirality=True,
                                                      includeRedundantEnvironments=True)
    parents, products, changes, sites = [], [], [], []
    for row in structures.itertuples(index=False):
        p = Chem.MolFromSmiles(row.parent_smiles)
        v = Chem.MolFromSmiles(row.variant_smiles)
        i = int(row.parent_n_idx)
        if p is None or v is None or p.GetAtomWithIdx(i).GetAtomicNum() != 7:
            raise ValueError("Invalid site or graph")
        a = whole.GetSparseCountFingerprint(p).GetNonzeroElements()
        b = whole.GetSparseCountFingerprint(v).GetNonzeroElements()
        parents.append(parent.GetSparseCountFingerprint(p).GetNonzeroElements())
        products.append(b)
        changes.append({k: b.get(k, 0) - a.get(k, 0) for k in a.keys() | b.keys()
                        if b.get(k, 0) != a.get(k, 0)})
        sites.append(site.GetSparseCountFingerprint(p, fromAtoms=[i]).GetNonzeroElements())
    modulation = .5 + .5 * cosine(parents)
    change, local = cosine(changes), cosine(sites)
    mixed = .5 * (change + local)
    if not np.allclose(mixed * modulation, full, atol=1.e-11, rtol=0):
        raise ValueError("Reconstruction of the frozen update kernel failed")
    result = dict(full=full, product_r3=cosine(products), change=change, site=local,
                  no_parent=mixed, change_parent=change * modulation, site_parent=local * modulation)
    if tuple(result) != ARMS[:-1] or any(not np.isfinite(g).all() for g in result.values()):
        raise ValueError("Incomplete kernel collection")
    return result


def predict(bank, zero, q, left, obs):
    right = left + 1
    if len(left) != 8 or np.intersect1d(q, np.r_[left, right]).size:
        raise ValueError("Invalid purchase set")
    preds = [base.adjust(g, zero, q, left, right, obs) for g in bank.values()]
    # Whole-product vectors can be very similar within a pair. Match the
    # mean squared distance on purchased structures only, keeping ridge fixed.
    def variance(g):
        return float(np.mean(g[left, left] + g[right, right] - 2 * g[left, right]))
    target, raw = variance(bank["full"]), variance(bank["product_r3"])
    if target <= 1.e-12 or raw < -1.e-12:
        raise ValueError("Invalid contrast variance")
    # If every product pair is indistinguishable, retain the unscaled ties.
    scale = target / raw if raw > 1.e-12 else 1.
    ids = np.r_[q, left, right]
    j = np.arange(8) + len(q)
    scaled = scale * bank["product_r3"][np.ix_(ids, ids)]
    preds.append(base.adjust(scaled, zero[ids], np.arange(len(q)), j, j + 8, obs))
    return np.column_stack(preds), scale, raw <= 1.e-12


def run_source(idx, source, frame, menus):
    structure = frame[source_swap.STRUCTURE]
    full = base.design_matrix(structure)
    identity = study.identities(frame, menus)
    sim = controls.parent_similarity(frame, menus)
    frozen, bills = prior.schedules(idx, source, menus, identity, full,
                                     frame.chem_site.to_numpy(float), sim)
    paid = [r for r in bills if r["policy"] == POLICY]
    if len(paid) != 800:
        raise ValueError("Wrong number of Trace purchases")
    bank = kernels(structure, full)
    values = np.full((len(study.REPS), len(menus), len(ARMS), len(audit.COLS)), np.nan)
    zero = np.zeros((len(frame), 1))
    y = frame.variant_y.to_numpy(float)
    scales, degenerate = [], 0
    for i, (tag, test, orders) in enumerate(frozen, 1):
        rep = tag["rep"] - 1
        if not np.isnan(values[rep, test]).all():
            raise ValueError("Parent repeated in evaluation layout")
        view = menus.loc[test].reset_index(drop=True).copy()
        view["left"] = view["size"].cumsum() - view["size"]
        q = np.flatnonzero(np.repeat(test, menus["size"].to_numpy()))
        left = menus.left.to_numpy()[orders[POLICY]]
        pred, scale, fixed = predict(bank, zero, q, left, y[left] - y[left + 1])
        scales.append(scale)
        degenerate += int(fixed)
        loss, hit = base.outcomes(y[q], pred, view)
        values[rep, test] = np.stack((loss, hit, loss >= audit.LARGE), axis=-1)
        if i % 25 == 0:
            print(f"B47 {source} {i}/{len(frozen)} folds", flush=True)
    if not np.isfinite(values).all():
        raise ValueError("Missing held-out values")
    return values, paid, dict(minimum=min(scales), maximum=max(scales), unscaled_folds=degenerate)


def main(out: Path, threads: int):
    ref = reference()
    frame, _ = base.frozen_inputs()
    effects, clusters, replay, orders, scales = [], [], [], [], {}
    with threadpool_limits(limits=threads):
        for idx, (source, count) in enumerate(base.SOURCES.items()):
            data = frame.loc[frame.source.eq(source)].reset_index(drop=True)
            menus = base.groups(data, count)
            expected = ref.loc[source]
            if expected.parents != count or expected.layouts != len(study.REPS):
                raise ValueError("Wrong B43 reference population")
            values, paid, scales[source] = run_source(idx, source, data, menus)
            orders.extend(paid)
            means = values.mean(axis=0).mean(axis=0)
            for key, v in zip(audit.COLS, means[0], strict=True):
                old = expected["update_" + key]
                replay.append(dict(target=source, endpoint=key, observed=v, archived=old,
                                   match=bool(np.isclose(v, old, atol=audit.TOL, rtol=0))))
            weights = {}
            for j, label in enumerate(("protocol_id", "backbone_id")):
                n = menus[label].nunique()
                rng = np.random.default_rng([SEED, idx, j])
                weights[label] = rng.multinomial(n, np.full(n, 1. / n), size=audit.DRAWS).astype(float)
            for k, name in enumerate(ARMS[1:], 1):
                tag = dict(target=source, policy=POLICY, budget=16, prior="no_prior",
                           control=name, primary=name == PRIMARY)
                delta = values[:, :, 0] - values[:, :, k]
                d = pd.DataFrame(delta.mean(axis=0), columns=audit.COLS)
                record = dict(**tag, parents=count, layouts=len(study.REPS),
                              lower_layouts=int((delta[:, :, 0].mean(axis=1) < -audit.TOL).sum()),
                              lower_parents=int(d.regret.lt(-audit.TOL).sum()),
                              higher_parents=int(d.regret.gt(audit.TOL).sum()))
                for j, key in enumerate(audit.COLS):
                    record["full_" + key] = means[0, j]
                    record["control_" + key] = means[k, j]
                    record["delta_" + key] = d[key].mean()
                effects.append(record)
                for label, w in weights.items():
                    audit.summarize(d, menus[label], w, dict(**tag, cluster=label), clusters)
    pd.DataFrame(effects).to_csv(out/"feature_effects.csv", index=False)
    pd.DataFrame(clusters).to_csv(out/"feature_clusters.csv", index=False)
    pd.DataFrame(replay).to_csv(out/"feature_replay.csv", index=False)
    bill = out/"feature_purchases_local.csv"
    pd.DataFrame(orders).to_csv(bill, index=False)
    checks = sum(int(r["match"]) for r in replay)
    primary = [r for r in effects if r["primary"]]
    ok = (checks == len(replay) == 6 and len(primary) == 2 and len(effects) == 14
          and len(clusters) == 84 and len(orders) == 1600)
    result = dict(status="OK" if ok else "REVIEW", folds=200, replay=checks, checks=len(replay),
                  kernels=len(ARMS), lower_vs_product=sum(int(r["delta_regret"] < -audit.TOL)
                  for r in primary) if ok else None)
    split.write(out/"feature_status.json", dict(**result, archive_sha256=PIN, bill_sha256=split.sha(bill),
        seed=SEED, draws=audit.DRAWS, ridge=base.RIDGE, rdkit=rdBase.rdkitVersion,
        primary="Full minus product_r3 mean regret at 16 measurements. Negative favors full.",
        features="Chiral Morgan count cosine. Whole product and signed change use radius 3, "
                 "site uses radius 6, parent modulation uses one half plus half the radius 2 parent cosine.",
        matched="Product kernel scaled to match mean squared full-kernel donor contrast length per fold.",
        scale_factors=scales, arms=list(ARMS),
        limits="All arms use the same eight full-kernel Trace pairs. No feature-specific redesign. "
               "Conditional evaluation-cluster sensitivity on these studies after averaging layouts "
               "within parent. Shared purchases and method selection are outside the interval calculation."))
    print("B_FEATURE_{status} replay={replay}/{checks} kernels={kernels} "
          "lower_vs_product={lower_vs_product}/2".format(**result), flush=True)
    return result
