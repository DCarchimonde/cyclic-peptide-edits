"""B100. Reselect under donor unavailability, preserving every original query."""
import argparse
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import choice_value as cv
import cluster_review as audit
import coverage_challenge as split
import heldout_design as study
import paired_budget as prior
import query_design as query
import source_swap
import support_design as base

K, R = 8, 32
DRAWS, SEED = 128, 20261214100
TOP = (1, 2, 4, 8)
DOPT = ("d_opt_binary", "d_opt_exchange")
ARMS = (*DOPT, "random_binary")
PIN = "a66e15c2346bf5ae7dc74b813fcc4ae1313d9a6918e8088a79f69e1c548e8a1a"
METRICS = ("regret", "hit", "large_loss")


def reference():
    path = base.ROOT / "choice_review/decision_effects.csv"
    if hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest() != PIN:
        raise ValueError("Restore the original B57 decision_effects.csv")
    df = pd.read_csv(path, float_precision="round_trip")
    use = df[df.policy.eq("robust_choice") & df.control.isin(ARMS) & df.budget.notna()]
    return use.set_index(["target", "control", "budget"], verify_integrity=True)


def determinant(pool, bb, gram):
    """Exact B28 greedy updates on the diagonal and candidate-to-pivot columns."""
    labels = bb[pool]
    if len(np.unique(labels)) < K:
        raise ValueError("Fewer than eight eligible backbones")
    cov = gram[0][np.ix_(pool, pool)]
    diag = np.diag(cov).copy()
    ok = np.ones(len(pool), bool)
    chosen, updates = [], []
    for _ in range(K):
        j = study._choose(diag, labels, ok)
        chosen.append(j)
        col = cov[:, j].copy()
        for u, v in updates:
            col -= u * u[j] / v
        if abs(col[j] - diag[j]) > 1e-12:
            raise ArithmeticError("Inconsistent pivot")
        scale = col[j] + base.RIDGE
        diag -= col * col / scale
        updates.append((col, scale))
    # The volume-only B55 search uses just r. Keep all candidates in pool order.
    view = cv.World(gram[1][np.ix_(pool, pool)] + np.eye(len(pool)) * base.RIDGE, np.empty((0, len(pool))), 0.)
    updated, _ = cv.exchange((view,), np.empty(0), labels, chosen, volume=True)
    return pool[np.stack((chosen, updated))]


def deletions(idx, bb, proto, eligible, intact):
    """Study-wide outages. The same scenario acts on all one hundred folds."""
    n = len(bb)
    avail = np.unique(bb[eligible])
    size = np.bincount(bb[eligible], minlength=bb.max()+1)
    exposure = np.zeros_like(size)
    for k in range(K):
        np.add.at(exposure, bb[intact[:, :, k]].ravel(), K-k)
    top = avail[np.argsort(-exposure[avail], kind="stable")[:max(TOP)]]
    if exposure.sum() != len(intact) * 2 * sum(range(1, K+1)) or exposure[top[-1]] == 0:
        raise ValueError("Insufficient cumulative exposure")
    entries, masks = [], []

    def add(kind, index, mask, k=None):
        masks.append(mask)
        entries.append(dict(scenario=kind, index=int(index), k=k,
                            removed_menus=int(mask[eligible].sum())))

    add("intact", 0, np.zeros(n, bool))
    for key in np.unique(proto[eligible]):
        add("sublibrary", key, proto == key)
    for key in avail:
        add("backbone", key, bb == key, 1)
    for k in TOP:
        add("high_use", k, np.isin(bb, top[:k]), k)
    for draw in range(DRAWS):
        rng = np.random.default_rng([SEED, idx, draw])
        peers = np.empty_like(top)
        for count in np.unique(size[top]):
            where = size[top] == count
            peers[where] = rng.permutation(avail[size[avail] == count])[:where.sum()]
        for k in TOP:
            if len(set(peers[:k])) != k or not np.array_equal(size[peers[:k]], size[top[:k]]):
                raise ValueError("Incorrect controls for menu counts")
            add("matched", draw, np.isin(bb, peers[:k]), k)
    return pd.DataFrame(entries), np.stack(masks), top


def random_plans(idx, tag, pool, bb, removed, sublibrary):
    """Shared permutations. Filter before deduplicating for partial outages."""
    key = [idx, tag["rep"], tag["block"]]
    orders = np.empty((len(removed), R, K), dtype=np.int32)
    for j in range(R):
        perm = np.random.default_rng([prior.SEED, 0, *key, j]).permutation(pool)
        # For a whole-backbone outage, exclusion commutes with deduplication.
        # At most eight backbones vanish. Keep the first sixteen distinct ones.
        ix = np.sort(np.unique(bb[perm], return_index=True)[1])[:K+max(TOP)]
        first = perm[ix]
        if len(first) < K:
            raise ValueError("Insufficient random pool")
        mask = removed[:, first].copy()
        mask[sublibrary] = False
        slots = np.argsort(mask, axis=1, kind="stable")[:, :K]
        if np.take_along_axis(mask, slots, axis=1).any():
            raise ValueError("No complete random prefix")
        orders[:, j] = first[slots]
        for h in sublibrary:
            if removed[h, first[:K]].any():
                clean = perm[~removed[h, perm]]
                ix = np.sort(np.unique(bb[clean], return_index=True)[1])[:K]
                orders[h, j] = clean[ix]
    return orders


def rerank(pool, bb, gram, removed, intact):
    """Reuse a schedule only when further exclusions remove no winning choice."""
    orders = np.empty((len(removed), 2, K), dtype=int)
    # For any survivor subset, each greedy winner remains best if still present.
    # The exchange pass changes each coordinate once, so the greedy and final
    # lists together include every intermediate winner. All other pools rerun.
    valid = ~removed[:, intact].any(axis=(1, 2))
    orders[valid] = intact
    for i in np.flatnonzero(~valid):
        if valid[i]:
            continue
        new = determinant(pool[~removed[i, pool]], bb, gram)
        possible = np.flatnonzero(~valid)
        keep = possible[~removed[possible][:, new].any(axis=(1, 2))]
        lost = pool[removed[i, pool]]
        if len(lost):
            keep = keep[removed[np.ix_(keep, lost)].all(axis=1)]
        if i not in keep:
            raise ValueError("Infeasible replan")
        orders[keep] = new
        valid[keep] = True
    return orders


def concentration(source, orders, bb, top, n_eligible):
    info = []
    for a, arm in enumerate(ARMS):
        panels = orders[:, 0, a:a+1 if a < 2 else None]
        for k in (1, K):
            pooled = bb[panels[..., :k]].ravel()
            share = np.bincount(pooled) / len(pooled)
            info.append(dict(target=source, arm=arm, budget=2*k, eligible=n_eligible,
                             distinct=int((share > 0).sum()), effective=1/(share @ share),
                             largest_share=share.max(),
                             **{f"joint_top_{v}_share": np.isin(pooled, top[:v]).mean() for v in TOP}))
    return info


def freeze(idx, source, menus, ids, gram):
    layouts = study.layouts(idx, source, menus, ids, [])
    bb = pd.factorize(menus.backbone_id, sort=True)[0]
    proto = pd.factorize(menus.protocol_id, sort=True)[0]
    eligible = np.unique(np.concatenate([pool for _, _, pool in layouts]))
    left = menus.left.to_numpy()[eligible]
    cov = np.zeros((len(menus), len(menus)))
    cov[np.ix_(eligible, eligible)] = query.contrast_kernel(gram, left, left+1, left, left+1)
    exchange = np.zeros_like(cov)
    h = gram[:, left] - gram[:, left+1]
    exchange[np.ix_(eligible, eligible)] = h[left] - h[left+1]
    cov = (cov, exchange)
    intact = np.stack([determinant(pool, bb, cov) for _, _, pool in layouts])
    grid, removed, top = deletions(idx, bb, proto, eligible, intact)
    orders = np.empty((len(layouts), len(grid), 2+R, K), dtype=np.int16)
    pool_loss = np.zeros((len(layouts), len(grid)), dtype=int)
    nverified = 0
    for j, (tag, test, pool) in enumerate(layouts):
        pool_loss[j] = removed[:, pool].sum(axis=1)
        orders[j, :, :2] = rerank(pool, bb, cov, removed, intact[j])
        orders[j, :, 2:] = random_plans(idx, tag, pool, bb, removed,
                                          np.flatnonzero(grid.scenario.eq("sublibrary")))
        o = orders[j]
        if (not np.isin(o, pool).all() or removed[np.arange(len(o))[:, None, None], o].any()
                or (np.diff(np.sort(bb[o], axis=-1), axis=-1) == 0).any()):
            raise ValueError("Incorrect donor identity, exclusion or cost")
        for keys in (ids[3], ids[4]):
            # Each pair's endpoints and all cross-backbone aliases were checked
            # by B28. Explicitly check uniqueness among all eligible endpoints.
            p = menus.left.to_numpy()[pool]
            endpoints = np.r_[keys[p], keys[p+1]]
            by = pd.DataFrame(dict(key=endpoints, bb=np.tile(bb[pool], 2)))
            if (keys[p] == keys[p+1]).any() or by.groupby("key").bb.nunique().max() > 1:
                raise ValueError("Two billed variants could have the same identity")
        # Independently rebuild one matched and one single removal per fold.
        verify = (np.flatnonzero(grid.scenario.eq("matched"))[j],
                  np.flatnonzero(grid.scenario.eq("backbone"))[j % len(np.unique(bb[eligible]))])
        for h in verify:
            clean = pool[~removed[h, pool]]
            full = determinant(clean, bb, cov)
            if not np.array_equal(o[h, :2], full):
                raise ValueError("Masked determinant schedules changed")
            for s in (0, R-1):
                rng = np.random.default_rng([prior.SEED, 0, idx, tag["rep"], tag["block"], s])
                chosen = {}
                for m in rng.permutation(pool):
                    if m in clean:
                        chosen.setdefault(bb[m], m)
                    if len(chosen) == K:
                        break
                if not np.array_equal(o[h, 2+s], list(chosen.values())):
                    raise ValueError("Random purchase order changed")
            nverified += 4
        if (j+1) % 20 == 0:
            print(f"B100 {source} {j+1}/100 orders finalized", flush=True)
    if len(layouts) != 100 or not np.all(np.asarray([t for _, t, _ in layouts]).sum(0) == 20):
        raise ValueError("Changed query denominator")
    grid["removed_per_fold"] = pool_loss.mean(axis=0)
    grid["affected_pools"] = (pool_loss > 0).sum(axis=0)
    for a, key in enumerate(DOPT):
        grid[key+"_changed"] = np.any(orders[:, :, a] != orders[:, :1, a], axis=-1).sum(axis=0)
    mix = concentration(source, orders, bb, top, len(np.unique(bb[eligible])))
    return layouts, grid, orders, mix, nverified


def score_orders(menus, gram, test, orders, y):
    """Score each distinct order once in a fold, then restore order multiplicities."""
    unique, code = np.unique(orders.reshape(-1, K), axis=0, return_inverse=True)
    view = menus.loc[test].reset_index(drop=True).copy()
    view["left"] = view["size"].cumsum() - view["size"]
    q = np.flatnonzero(np.repeat(test, menus["size"].to_numpy()))
    first = menus.left.to_numpy()[unique]
    # The first two axes map orders and decoders. Last two axes map budget and metric.
    sums = np.empty((len(unique), 2, K, 3))
    for offset in range(0, len(unique), 128):
        a = first[offset:offset+128]
        residual = y[a] - y[a+1]
        labels = np.stack((residual, np.sign(residual)), axis=2)
        cross = (gram[q[:, None, None], a] - gram[q[:, None, None], a+1]).swapaxes(0, 1)
        l, r = a[:, :, None], a[:, None, :]
        system = ((gram[l, r] - gram[l, r+1]) - (gram[l+1, r] - gram[l+1, r+1])
                  + base.RIDGE*np.eye(K))
        for k in range(1, K+1):
            coeff = np.linalg.solve(system[:, :k, :k], labels[:, :k])
            pred = (cross[:, :, :k] @ coeff).swapaxes(0, 1).reshape(len(q), -1)
            loss, hit = base.outcomes(y[q], pred, view)
            raw = np.stack((loss, hit, loss >= audit.LARGE), axis=-1)
            sums[offset:offset+len(a), :, k-1] = raw.sum(axis=0).reshape(len(a), 2, 3)
    indexed = code.reshape(orders.shape[:2])
    return sums[indexed, :, :, 0], sums[indexed[0]], len(unique)


def replay(source, intact, reference_table, rows):
    original = np.concatenate((intact[:2], intact[2:].mean(axis=0, keepdims=True)), axis=0)
    for i, method in enumerate(ARMS):
        for k in range(K):
            previous = reference_table.loc[source, method, 2*(k+1)]
            for j, metric in enumerate(METRICS):
                old = float(previous["control_"+metric])
                now = float(original[i, 0, k, j])
                rows.append(dict(target=source, method=method, budget=2*(k+1), metric=metric,
                                 archived=old, reproduced=now, match=abs(old-now) <= audit.TOL))
    if not all(x["match"] for x in rows):
        raise ValueError("B57 intact replay failed")


def summarize(source, grid, totals, details, ranges, targeted):
    # Within each parent, all eight cost levels have the same weight.
    costs = totals.mean(axis=-1)
    for j, decoder in enumerate(("full", "sign")):
        mc = costs[:, 2:, j]
        for i, method in enumerate(DOPT):
            fixed = costs[:, i, j]
            delta = fixed - mc.mean(axis=1)
            paired_mc = mc - mc[:1]
            tag = dict(target=source, method=method, decoder=decoder)
            keep = ~grid.scenario.eq("matched")
            detail = grid.loc[keep, ["scenario", "index", "k", "removed_menus",
                                     "removed_per_fold", "affected_pools"]].copy()
            detail["orders_changed"] = grid.loc[keep, method+"_changed"]
            detail["regret"] = fixed[keep]
            detail["random_regret"] = mc[keep].mean(axis=1)
            detail["delta"] = delta[keep]
            detail["delta_change"] = delta[keep]-delta[0]
            detail["mcse"] = mc[keep].std(axis=1, ddof=1)/np.sqrt(R)
            detail["change_mcse"] = paired_mc[keep].std(axis=1, ddof=1)/np.sqrt(R)
            detail["sign_minus_full"] = (costs[keep, i, 1] - costs[keep, i, 0])
            detail["delta_at_16"] = totals[keep, i, j, -1] - totals[keep, 2:, j, -1].mean(axis=1)
            details.append(detail.assign(**tag))
            for kind in ("sublibrary", "backbone"):
                sub = detail[detail.scenario.eq(kind)]
                lo, hi = sub.delta.min(), sub.delta.max()
                ranges.append(dict(**tag, unit=kind, primary=(j == 0 and kind == "sublibrary"),
                                  count=len(sub), intact=delta[0],
                                  minimum=lo, maximum=hi,
                                  largest_increase=hi-delta[0],
                                  worst_index=int(sub.loc[sub.delta.idxmax(), "index"]),
                                  worst_mcse=sub.loc[sub.delta.idxmax(), "mcse"],
                                  lower=int((sub.delta < -audit.TOL).sum()),
                                  every_lower=hi < -audit.TOL,
                                  sign_minus_full_min=sub.sign_minus_full.min(),
                                  sign_minus_full_max=sub.sign_minus_full.max(),
                                  max_paired_mcse=sub.change_mcse.max()))
            for k in TOP:
                high, = np.flatnonzero(grid.scenario.eq("high_use") & grid.k.eq(k))
                match = np.flatnonzero(grid.scenario.eq("matched") & grid.k.eq(k))
                if (len(match) != DRAWS or
                        not grid.removed_menus.iloc[match].eq(grid.removed_menus.iloc[high]).all()):
                    raise ValueError("Matched deletion size changed")
                low, med, up = np.quantile(delta[match], [.025, .5, .975])
                targeted.append(dict(**tag, k=k, removed_menus=int(grid.removed_menus.iloc[high]),
                                     intact=delta[0], high_use=delta[high],
                                     high_use_change=delta[high]-delta[0],
                                     high_use_minus_median=delta[high]-med,
                                     matched_p025=low, matched_median=med, matched_p975=up,
                                     matched_at_least_as_high=int((delta[match] >= delta[high]-audit.TOL).sum()),
                                     draws=DRAWS, matched_lower=int((delta[match] < -audit.TOL).sum())))


def digest(orders, layouts):
    h = hashlib.sha256()
    for i, (_, test, pool) in enumerate(layouts):
        h.update(np.asarray(test, dtype="u1").tobytes())
        h.update(np.asarray(pool, dtype="<i4").tobytes())
        h.update(np.asarray(orders[i], dtype="<i2").tobytes())
    return h.hexdigest()


def main(out: Path, threads=1):
    if (base.SOURCES != {"2020_Townsend": 636, "2021_Kelly": 458} or base.RIDGE != .25 or
            study.REPS != tuple(range(1, 21)) or study.NBUY != K or prior.STREAMS != R or
            prior.SEED != 2026121346 or split.SEED != 2026121222 or threads < 1 or
            source_swap.STRUCTURE != ["pair_id", "parent_smiles", "variant_smiles", "parent_n_idx"]):
        raise ValueError("Historical benchmark changed")
    out.mkdir(exist_ok=True, parents=True)
    if any(out.iterdir()):
        raise ValueError("Use a fresh output folder")
    ref = reference()
    tables, _ = base.frozen_inputs()
    archive, hashes, replays, concentration_rows = {}, {}, [], []
    details, ranges, targeted = [], [], []
    verified, unique = 0, 0
    with threadpool_limits(limits=threads):
        for idx, (source, n) in enumerate(base.SOURCES.items()):
            frame = tables.loc[tables.source.eq(source)].reset_index(drop=True)
            menus = base.groups(frame, n)
            ids = study.identities(frame, menus)
            gram = base.design_matrix(frame[source_swap.STRUCTURE])
            layouts, grid, orders, mix, checked = freeze(idx, source, menus, ids, gram)
            verified += checked
            archive[source] = (menus, gram, layouts, grid, orders)
            hashes[source] = digest(orders, layouts)
            concentration_rows.extend(mix)
        split.write(out / "plan.json", dict(
            question="Does integrated D-opt minus random regret stay negative after every single donor sublibrary deletion?",
            primary="Full ridge coefficients and raw paired labels under each single sublibrary deletion.",
            secondary="Sign-only labels, single backbone deletion, most reused joint sets and matched controls.",
            input_blobs=base.ARCHIVE, B57_lf=PIN, stream_seed=prior.SEED, streams=R, split_seed=split.SEED,
            budgets=list(range(2, 17, 2)), matched_seed=SEED, matched_draws=DRAWS, top=list(TOP),
            order_hashes=hashes, code_sha256_lf=hashlib.sha256(
                Path(__file__).read_bytes().replace(b"\r\n", b"\n")).hexdigest()))
        for source, (menus, gram, layouts, grid, orders) in archive.items():
            y = tables.loc[tables.source.eq(source), "variant_y"].to_numpy(float)
            totals = np.zeros((len(grid), 2+R, 2, K))
            intact = np.zeros((2+R, 2, K, 3))
            for i, (_, test, _) in enumerate(layouts):
                loss, replay_values, count = score_orders(menus, gram, test, orders[i], y)
                totals += loss
                intact += replay_values
                unique += count
            if (digest(orders, layouts) != hashes[source] or not np.isfinite(totals).all()
                    or not np.array_equal(totals[0], intact[..., 0])):
                raise ValueError("Invalid losses or changed schedules")
            totals /= len(menus)*20
            intact /= len(menus)*20
            replay(source, intact, ref, replays)
            summarize(source, grid, totals, details, ranges, targeted)
            print(f"B100 {source} scored {len(grid)} scenarios", flush=True)
    if len(replays) != 144 or len(ranges) != 16 or len(targeted) != 32:
        raise ValueError("Missing reports")
    files = {"replay": replays, "concentration": concentration_rows, "omissions": pd.concat(details),
             "ranges": ranges, "targeted": targeted}
    for name, frame in files.items():
        pd.DataFrame(frame).to_csv(out / (name+".csv"), index=False, lineterminator="\n")
    n = sum(x["every_lower"] for x in ranges if x["primary"])
    result = dict(status="OK", replay=len(replays), lower_after_each_deletion=int(n),
                  matched_order_checks=verified, distinct_fold_orders_scored=unique,
                  sha256={p.name: split.sha(p) for p in sorted(out.iterdir())})
    split.write(out/"status.json", result)
    print(f"B100_STABILITY_OK replay=144/144 lower_after_each_deletion={n}/4", flush=True)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--threads", type=int, default=1)
    args = p.parse_args()
    main(args.out, args.threads)
