"""Choose measured calibration panels for a known list of unmeasured site choices."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import support_challenge as challenge
import support_design as base


METHODS = ("query_trace", "query_nearest", *challenge.STRATEGIES, "frozen_chem")
PRIMARY = ("coverage", "contrast_d_opt")
REFERENCE = base.ROOT / "support_challenge/challenge.csv"


def query_contrasts(panels, mask):
    """Total weight one. Every target parent contributes equally, including 3+ options."""
    lhs, rhs, weights = [], [], []
    targets = panels.loc[mask]
    for start, length in targets[["left", "size"]].itertuples(index=False, name=None):
        i, j = np.triu_indices(int(length), 1)
        lhs.extend(start + i)
        rhs.extend(start + j)
        weights.extend([1.0 / (len(targets) * len(i))] * len(i))
    return np.asarray(lhs), np.asarray(rhs), np.asarray(weights)


def contrast_kernel(gram, i, j, k, l):
    return gram[np.ix_(i, k)] - gram[np.ix_(i, l)] - gram[np.ix_(j, k)] + gram[np.ix_(j, l)]


def choose_index(gain, picked, fallback):
    gain = gain.copy()
    gain[picked] = -np.inf
    index = int(np.argmax(gain))
    if gain[index] > np.finfo(float).eps:
        return index, False
    return next(int(j) for j in fallback if j not in picked), True


def query_plans(cov, cross, query_var, weights, fallback):
    # Only structure-derived contrasts enter. The candidates' similarity space
    # and the within-target-parent weights are fixed before selecting any assay.
    remaining = cov.copy()
    residual = cross.copy()
    trace, nearest = [], []
    fallback_count = dict(query_trace=0, query_nearest=0)
    denom = np.maximum(query_var[:, None], 0) * np.maximum(np.diag(cov), 0)[None, :]
    similarity = np.divide(cross**2, denom, out=np.zeros_like(cross), where=denom > 1e-14)
    similarity = np.clip(similarity, 0, 1)
    best = np.zeros(len(weights))
    for _ in range(challenge.BUDGET):
        gain = (weights @ (residual**2)) / (base.RIDGE + np.diag(remaining))
        j, tied = choose_index(gain, trace, fallback)
        trace.append(j)
        fallback_count["query_trace"] += int(tied)
        col = remaining[:, j].copy()
        noise = base.RIDGE + col[j]
        residual -= np.outer(residual[:, j].copy(), col) / noise
        remaining -= np.outer(col, col) / noise

        gain = weights @ np.maximum(similarity - best[:, None], 0)
        k, tied = choose_index(gain, nearest, fallback)
        nearest.append(k)
        fallback_count["query_nearest"] += int(tied)
        best = np.maximum(best, similarity[:, k])
    return dict(query_trace=trace, query_nearest=nearest), fallback_count


def run_repeat(source_index, rep, panels, gram, sim, prior, y, selections):
    rng = np.random.default_rng([challenge.NEW_SEED, source_index, rep])
    block, pools = challenge.assignments("sublibrary_out", panels, rng)
    starts = panels.left.to_numpy()
    sizes = panels["size"].to_numpy()
    codes = panels.protocol_id.to_numpy()
    backbones = panels.backbone_id.to_numpy()
    ids = panels.group_id.to_numpy()
    options = np.repeat(block, sizes)
    pred = np.full((len(options), len(METHODS)), np.nan)
    pred[:, -1] = prior[:, 1]
    for fold in np.unique(block):
        target = block == fold
        q = np.flatnonzero(options == fold)
        excluded = set(backbones[target])
        pool = [rng.choice(ix) for key, ix in pools.items() if key not in excluded]
        order = rng.permutation(np.asarray(pool, dtype=int))
        if (len(set(backbones[order])) != len(order) or set(backbones[order]) & excluded
                or set(codes[order]) & set(codes[target]) or not np.all(sizes[order] == 2)):
            raise ValueError("Invalid candidate pool for sublibrary holdout")
        extra = np.random.default_rng([challenge.NEW_SEED, source_index, rep, int(fold), 77, 0])
        plans = challenge.select(order, starts, codes, sim, gram, extra)
        left = starts[order]
        right = left + 1
        u, v, weights = query_contrasts(panels, target)
        cov = contrast_kernel(gram, left, right, left, right)
        cross = contrast_kernel(gram, u, v, left, right)
        qvar = gram[u, u] + gram[v, v] - 2 * gram[u, v]
        to_index = {g: j for j, g in enumerate(order)}
        fallback = [to_index[g] for g in plans["contrast_d_opt"]]
        new, ties = query_plans(cov, cross, qvar, weights, fallback)
        plans.update({name: order[indices] for name, indices in new.items()})
        # All panels for every policy are chosen before any support response is used.
        for column, name in enumerate(METHODS[:-1]):
            chosen = plans[name]
            if len(set(chosen)) != challenge.BUDGET or not set(chosen) <= set(order):
                raise ValueError("Inconsistent assay budget")
            ix = [to_index[g] for g in chosen]
            l, r = starts[chosen], starts[chosen] + 1
            pred[q, column] = base.adjust(gram, prior, q, l, r, y[l] - y[r])[:, 1]
            k = cross[:, ix]
            system = cov[np.ix_(ix, ix)] + base.RIDGE * np.eye(len(ix))
            captured = np.sum(k * np.linalg.solve(system, k.T).T, axis=1)
            selections.append(dict(repeat=rep, query_library=codes[target][0], method=name,
                                   target_parents=int(target.sum()), pool=len(order), fallback=ties.get(name, 0),
                                   structural_variance=float(weights @ qvar),
                                   structural_variance_reduction=float(weights @ captured),
                                   selected_groups="|".join(ids[chosen])))
    return base.outcomes(y, pred, panels)


def run_series(index, source, data, archived, out):
    frame = data.loc[data.source.eq(source)].reset_index(drop=True)
    panels = base.groups(frame, base.SOURCES[source])
    prior = frame[list(base.PRIORS)].to_numpy(float)
    y = frame.variant_y.to_numpy(float)
    base.verify_cold(panels, y, prior, archived)
    gram = base.design_matrix(frame[["pair_id", "parent_smiles", "variant_smiles", "parent_n_idx"]])
    sim = challenge.parent_similarity(frame, panels)
    selections, repeats = [], []
    for rep in range(base.REPEATS):
        repeats.append(run_repeat(index, rep, panels, gram, sim, prior, y, selections))
        if (rep + 1) % 5 == 0:
            print(f"{source} {rep+1}/{base.REPEATS} support draws", flush=True)
    loss = np.stack([v[0] for v in repeats])
    hit = np.stack([v[1] for v in repeats])
    x, h = loss.mean(axis=0), hit.mean(axis=0)
    parents = panels[["group_id", "parent_id", "backbone_id", "protocol_id"]].copy()
    by_library, summary = [], []
    for j, name in enumerate(METHODS):
        parents["loss_" + name] = x[:, j]
        parents["hit_" + name] = h[:, j]
        if j == 0:
            continue
        d = x[:, 0] - x[:, j]
        dh = h[:, 0] - h[:, j]
        differences = parents[["protocol_id", "backbone_id"]].assign(loss=d, hit=dh)
        groups = differences.groupby("protocol_id")
        means = groups.loss.mean()
        omitted = (d.sum() - groups.loss.sum()) / (len(d) - groups.size())
        for lib, part in groups:
            by_library.append(dict(source=source, sublibrary=lib, comparator=name, parents=len(part),
                                   d_regret=part.loss.mean(), d_hit=part.hit.mean()))
        summary.append(dict(source=source, comparator=name, primary=name in PRIMARY,
                            panels=challenge.BUDGET, parents=len(panels), sublibraries=len(means),
                            query_regret=x[:, 0].mean(), control_regret=x[:, j].mean(), d_regret=d.mean(),
                            query_hit=h[:, 0].mean(), control_hit=h[:, j].mean(), d_hit=dh.mean(),
                            d_sublibrary=means.mean(), d_backbone=differences.groupby("backbone_id").loss.mean().mean(),
                            lower_sublibraries=int((means < -base.TOL).sum()), omit_min=omitted.min(),
                            omit_max=omitted.max(), lower_repeats=int(((loss[:, :, 0] - loss[:, :, j]).mean(axis=1)
                                                                     < -base.TOL).sum()), repeats=base.REPEATS))
    parents.to_csv(out / f"{source}_parents.csv", index=False)
    pd.DataFrame(by_library).to_csv(out / f"{source}_sublibraries.csv", index=False)
    pd.DataFrame(selections).to_csv(out / f"{source}_selections.csv.gz", index=False)
    return summary


def check_reference(result, out):
    archive = pd.read_csv(REFERENCE)
    old = archive.loc[archive.regime.eq("sublibrary_out")].set_index(["source", "comparator"], verify_integrity=True)
    new = result.set_index(["source", "comparator"], verify_integrity=True)
    checks = []
    for source in base.SOURCES:
        for method in (*challenge.STRATEGIES, "frozen_chem"):
            reference = old.loc[(source, "parent_maxmin" if method == "coverage" else method)]
            prefix = "coverage_" if method == "coverage" else "control_"
            for metric in ("regret", "hit"):
                a = float(new.at[(source, method), "control_" + metric])
                z = float(reference[prefix + metric])
                checks.append(dict(source=source, method=method, metric=metric, archived=z,
                                   replay=a, match=bool(np.isclose(a, z, rtol=0, atol=1e-7))))
    table = pd.DataFrame(checks)
    table.to_csv(out / "challenge_replay.csv", index=False)
    return int(table["match"].sum()), len(table)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")
    args.out.mkdir(exist_ok=True, parents=True)
    rows = []
    with threadpool_limits(limits=args.threads):
        data, archived = base.frozen_inputs()
        for i, source in enumerate(base.SOURCES):
            rows.extend(run_series(i, source, data, archived, args.out))
    result = pd.DataFrame(rows)
    matches, total = check_reference(result, args.out)
    result["replay_ok"] = matches == total
    result.to_csv(args.out / "query_design.csv", index=False)
    focus = result.loc[result.primary]
    if len(focus) != len(PRIMARY)*len(base.SOURCES):
        raise ValueError("Incomplete primary comparison")
    both = int(focus.groupby("source").d_regret.max().lt(-base.TOL).sum())
    for r in focus.itertuples():
        print(f"{r.source} query_trace minus {r.comparator}: loss={r.d_regret:+.6f}, hit={r.d_hit:+.6f}")
    status = "OK" if matches == total else "REVIEW"
    paths = [Path(__file__), Path(base.__file__), Path(challenge.__file__), REFERENCE]
    meta = dict(status=status, sources=base.SOURCES, seed=challenge.NEW_SEED, support_panels=challenge.BUDGET,
                repeats=base.REPEATS, ridge=base.RIDGE, replay_matches=matches, replay_checks=total,
                primary_comparators=PRIMARY, sources_lower_vs_both=both,
                sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
                scope="Known structures and option sets of the held-out sublibrary. Calibration excludes its backbones.")
    (args.out / "summary.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    msg = (f"B_QUERY_DESIGN_{status} replay={matches}/{total} sources={len(base.SOURCES)} "
           f"panels={challenge.BUDGET} lower_vs_both={both}/{len(base.SOURCES)}")
    if matches != total:
        raise SystemExit(msg + " (see challenge_replay.csv)")
    print(msg)


if __name__ == "__main__":
    main()
