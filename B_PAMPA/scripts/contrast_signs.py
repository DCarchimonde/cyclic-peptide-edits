"""B45. What do the directions of the eight measured differences contribute?

Hold the purchased structures and the kernel fixed. For each fold, score
every possible assignment of the observed left/right values to the two sites
in each measured pair. The main comparator averages losses over assignments.
It does not average predictions before taking the highest scoring site.
"""
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import cluster_review as audit
import coverage_challenge as split
import heldout_design as study
import paired_priors as priors
import source_swap
import support_challenge as controls
import support_design as base


ARCHIVE = "b2fcb53a13b7b89bd374aff2e708659456e3b2d007f0788034649f88a502e41b"
POLICY, BUDGET = "query_trace_binary", 16
N = BUDGET // 2
MASKS = 2**N
TOL = 1e-7
ARMS = ("measured", "sign_average", "reversed", "unit", "cold")
METRICS = ("regret", "hit", "large_loss")


def reference():
    path = base.ROOT / "reference_review/prior_effects.csv"
    lf = path.read_bytes().replace(b"\r\n", b"\n")
    if ARCHIVE not in {hashlib.sha256(x).hexdigest() for x in (lf, lf.replace(b"\n", b"\r\n"))}:
        raise ValueError("Restore the archived B43 prior_effects.csv")
    if (priors.PRIMARY != (POLICY, BUDGET) or study.NBUY != N or study.REPS != tuple(range(1, 21))
            or tuple(audit.COLS) != METRICS or base.RIDGE != .25):
        raise ValueError("Changed B43 comparison design")
    df = pd.read_csv(path)
    selected = df.loc[df.policy.eq(POLICY) & df.budget.eq(BUDGET) & df.prior.eq("no_prior")
                      & df.contrast.eq("update_minus_cold")]
    if len(selected) != 2 or not selected.primary.eq(True).all():
        raise ValueError("Missing primary zero-prior reference")
    return selected.set_index("target", verify_integrity=True)


def forecasts(gram, q, left, right, measured, flips):
    # Only change the labels. The oriented structural contrast stays fixed.
    if (len(left) != N or len(np.unique(np.r_[left, right])) != BUDGET
            or np.intersect1d(q, np.r_[left, right]).size or not np.isfinite(measured).all()):
        raise ValueError("Incomplete or overlapping purchase")
    labels = np.column_stack((measured[:, None] * flips, np.sign(measured), np.zeros(N)))
    cross = gram[:, left] - gram[:, right]
    system = cross[left] - cross[right] + base.RIDGE * np.eye(N)
    predictions = cross[q] @ np.linalg.solve(system, labels)
    zero = np.zeros((len(gram), 1))
    actual = base.adjust(gram, zero, q, left, right, measured)[:, 0]
    swapped = base.adjust(gram, zero, q, right, left, -measured)[:, 0]
    if (not np.allclose(predictions[:, 0], actual, atol=1.e-10, rtol=0)
            or not np.allclose(predictions[:, :MASKS], -predictions[:, MASKS-1::-1], atol=1.e-10, rtol=0)
            or not np.allclose(actual, swapped, atol=1.e-10, rtol=0)
            or np.any(predictions[:, -1] != 0)):
        raise ValueError("Kernel replay or contrast orientation failed")
    return predictions


def evaluate(source, menus, gram, frozen, y, folds):
    # Column zero keeps all labels. The last mask reverses all labels.
    bits = (np.arange(MASKS)[None, :] >> np.arange(N)[:, None]) & 1
    flips = 1 - 2 * bits
    if len(np.unique(flips.T, axis=0)) != MASKS or flips.sum(axis=1).any():
        raise ValueError("Incomplete orientation enumeration")
    sizes = menus["size"].to_numpy()
    starts = menus.left.to_numpy()
    values = np.full((len(study.REPS), len(menus), len(ARMS), len(METRICS)), np.nan)
    for i, (tag, test, orders) in enumerate(frozen, 1):
        rep = tag["rep"] - 1
        if test.sum() == 0 or not np.isnan(values[rep, test]).all():
            raise ValueError("Empty query set or repeated query")
        left = starts[orders[POLICY]]
        right = left + 1
        q = np.flatnonzero(np.repeat(test, sizes))
        view = menus.loc[test].reset_index(drop=True).copy()
        view["left"] = np.cumsum(sizes[test]) - sizes[test]
        measured = y[left] - y[right]
        pred = forecasts(gram, q, left, right, measured, flips)
        loss, hit = base.outcomes(y[q], pred, view)
        x = np.stack((loss, hit, loss >= audit.LARGE), axis=-1)
        arms = np.stack((x[:, 0], x[:, :MASKS].mean(axis=1), x[:, MASKS-1],
                         x[:, MASKS], x[:, MASKS+1]), axis=1)
        values[rep, test] = arms
        spread = loss[:, :MASKS].mean(axis=0)
        lo, med, hi = np.quantile(spread, [.025, .5, .975])
        folds.append(dict(**tag, parents=len(view), nonzero_pairs=int(np.count_nonzero(measured)),
                          sign_masks=MASKS, flip_p025=lo, flip_median=med, flip_p975=hi,
                          masks_lower=int((spread < spread[0] - TOL).sum()),
                          masks_tied=int((np.abs(spread - spread[0]) <= TOL).sum()),
                          **{arm + "_regret": arms[:, j, 0].mean() for j, arm in enumerate(ARMS)}))
        if i % 25 == 0:
            print(f"B45 {source} {i}/{len(frozen)} folds", flush=True)
    if (not np.isfinite(values).all()
            or not np.allclose(values[:, :, -1], values[0, :, -1], atol=TOL, rtol=0)):
        raise ValueError("Missing query scores or inconsistent zero prior")
    return values


def summarize(idx, source, menus, values, ref, reports, clusters, replay, local):
    old = ref.loc[source]
    if old.parents != len(menus) or old.layouts != len(study.REPS):
        raise ValueError("Incorrect B43 query population")
    tag = dict(target=source, policy=POLICY, budget=BUDGET, prior="no_prior")
    avg = values.mean(axis=0)
    overall = avg.mean(axis=0)
    for arm, slot in (("update", 0), ("cold", -1)):
        for key, observed in zip(METRICS, overall[slot], strict=True):
            expected = old[arm + "_" + key]
            replay.append(dict(**tag, arm=arm, metric=key, observed=observed, expected=expected,
                               match=bool(np.isclose(observed, expected, atol=TOL, rtol=0))))
    table = menus[study.KEYS].assign(**tag)
    for j, arm in enumerate(ARMS):
        for k, key in enumerate(METRICS):
            table[arm + "_" + key] = avg[:, j, k]
    local.append(table)
    # Reuse B43's evaluation weights for each source and clustering variable.
    labels = menus[["protocol_id", "backbone_id"]].reset_index(drop=True)
    weights = {}
    for j, key in enumerate(labels):
        n = labels[key].nunique()
        rng = np.random.default_rng([priors.SEED, idx, j])
        weights[key] = rng.multinomial(n, np.full(n, 1. / n), size=audit.DRAWS).astype(float)
    for j, control in enumerate(ARMS[1:], 1):
        ident = dict(**tag, control=control, primary=control == "sign_average")
        delta = values[:, :, 0] - values[:, :, j]
        d = pd.DataFrame(delta.mean(axis=0), columns=METRICS)
        summary = {}
        for k, key in enumerate(METRICS):
            summary["measured_" + key] = overall[0, k]
            summary["control_" + key] = overall[j, k]
            summary["delta_" + key] = d[key].mean()
        reports.append(dict(**ident, parents=len(d), layouts=len(delta), **summary,
                            lower_layouts=int((delta[:, :, 0].mean(axis=1) < -TOL).sum()),
                            lower_parents=int(d.regret.lt(-TOL).sum()),
                            higher_parents=int(d.regret.gt(TOL).sum())))
        for key, draws in weights.items():
            audit.summarize(d, labels[key], draws, dict(**ident, cluster=key), clusters)


def main(out: Path, threads: int):
    ref = reference()
    data, _ = base.frozen_inputs()
    reports, clusters, folds, replay, local, purchases = [], [], [], [], [], []
    with threadpool_limits(limits=threads):
        for idx, source in enumerate(base.SOURCES):
            frame = data.loc[data.source.eq(source)].reset_index(drop=True)
            menus = base.groups(frame, base.SOURCES[source])
            identity = study.identities(frame, menus)
            gram = base.design_matrix(frame[source_swap.STRUCTURE])
            similarity = controls.parent_similarity(frame, menus)
            frozen, paid = priors.schedules(idx, source, menus, identity, gram,
                                           frame.chem_site.to_numpy(float), similarity)
            purchases.extend(row for row in paid if row["policy"] == POLICY)
            values = evaluate(source, menus, gram, frozen, frame.variant_y.to_numpy(float), folds)
            summarize(idx, source, menus, values, ref, reports, clusters, replay, local)
            del values, gram, similarity
    ledger, orders = "signs_parents_local.csv.gz", "signs_purchases_local.csv.gz"
    pd.concat(local, ignore_index=True).to_csv(out/ledger, index=False, compression="gzip")
    pd.DataFrame(purchases).to_csv(out/orders, index=False, compression="gzip")
    for filename, rows in (("effects", reports), ("clusters", clusters), ("folds", folds), ("replay", replay)):
        pd.DataFrame(rows).to_csv(out/f"signs_{filename}.csv", index=False)
    matches = sum(int(r["match"]) for r in replay)
    ok = (matches == len(replay) == 12 and len(reports) == 8 and len(clusters) == 48
          and len(folds) == 200 and len(purchases) == 1600)
    def lower(control):
        return sum(int(r["delta_regret"] < -TOL) for r in reports if r["control"] == control) if ok else None
    info = dict(status="OK" if ok else "REVIEW", replay=matches, checks=len(replay), folds=len(folds),
                masks=MASKS, lower_vs_sign_average=lower("sign_average"), lower_vs_unit=lower("unit"))
    split.write(out/"signs_status.json", dict(**info, policy=POLICY, budget=BUDGET, prior="no_prior",
        archive_sha256=ARCHIVE, seed=priors.SEED, draws=audit.DRAWS,
        local_sha256={n:split.sha(out/n) for n in (ledger, orders)},
        primary="Measured minus mean of the 256 within-pair label assignments, scored separately per fold.",
        controls="Reversed exchanges all labels. Unit uses sign of each paired difference, zero for exact ties. "
                 "Cold scores all sites equally. All comparisons keep the same structures and query menus.",
        direction="Negative favors measured values for regret and large loss. Positive favors measured for hit.",
        limits="Sign masks include the observed orientation and duplicates for tied measurements. "
               "Mask counts and fold quantiles describe fixed-purchase perturbations only. They are not p-values. "
               "Repeated folds share parents. Cluster intervals condition on the purchases, forecasts and "
               "two studies after averaging repeats within each evaluation parent."))
    print("B_SIGNS_{status} replay={replay}/{checks} masks={masks} "
          "lower_vs_sign_average={lower_vs_sign_average}".format(**info), flush=True)
    return info
