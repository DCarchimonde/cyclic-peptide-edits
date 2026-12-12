"""B_18. Swap the source of measured support while keeping each target sublibrary fixed."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import query_design as design
import support_challenge as challenge
import support_design as base


METHODS = ("query_trace", "query_nearest", "contrast_d_opt", "random")
BUDGETS = (4, 8, 16)
SOURCES = tuple(base.SOURCES)
PRIMARY = "query_trace"
ARCHIVE = base.ROOT / "query_design/query_design.csv"
STRUCTURE = ["pair_id", "parent_smiles", "variant_smiles", "parent_n_idx"]
SWAPS = [(origin, method, budget) for origin in ("same", "other")
         for method in METHODS for budget in BUDGETS]
REPLAY = [("b16", method, challenge.BUDGET) for method in METHODS]
FULL = ("full_no_prior", PRIMARY, challenge.BUDGET)
CHANCE = ("uniform_choice", "no_prior", 0)
COLUMNS = SWAPS + REPLAY + [FULL, CHANCE]
INDEX = {key: i for i, key in enumerate(COLUMNS)}


def order_pool(pools, excluded, rng):
    one_each = [rng.choice(ix) for key, ix in pools.items() if key not in excluded]
    return rng.permutation(np.asarray(one_each, dtype=int))


def select(gram, left, u, v, weights):
    """Return relative positions in the already shuffled, one-per-backbone pool."""
    right = left + 1
    # Preserve the B_15 arithmetic order for the D-optimal tie-breaks.
    d_cov = (gram[np.ix_(left, left)] + gram[np.ix_(right, right)]
             - gram[np.ix_(left, right)] - gram[np.ix_(right, left)])
    d_order = challenge.sequential(d_cov, False)
    cov = design.contrast_kernel(gram, left, right, left, right)
    cross = design.contrast_kernel(gram, u, v, left, right)
    qvar = gram[u, u] + gram[v, v] - 2*gram[u, v]
    plans, _ = design.query_plans(cov, cross, qvar, weights, d_order)
    plans.update(contrast_d_opt=d_order, random=list(range(challenge.BUDGET)))
    return plans, cov, cross, qvar


def predict(gram, prior, q, left, y):
    # Restrict the numerical solve to the selected pairs and the target options.
    idx = np.concatenate([left, left+1, q])
    l = np.arange(len(left))
    r = l + len(left)
    query = np.arange(2*len(left), len(idx))
    return base.adjust(gram[np.ix_(idx, idx)], prior[idx], query, l, r, y[left]-y[left+1])


def matched_draws(series_index, target, donor, gram, out):
    name = SOURCES[series_index]
    recipient, panels = target
    foreign, other = donor
    n = len(recipient)
    starts = panels.left.to_numpy()
    foreign_starts = other.left.to_numpy() + n
    basis = panels.backbone_id.to_numpy()
    codes = panels.protocol_id.to_numpy()
    sizes = panels["size"].to_numpy()
    ids = panels.group_id.to_numpy()
    other_ids = other.group_id.to_numpy()
    other_basis = other.backbone_id.to_numpy()
    y = np.concatenate([recipient.variant_y.to_numpy(float), foreign.variant_y.to_numpy(float)])
    zero = np.zeros((len(y), 1))
    # The archived chem_site prior is for the separate within-source B_16 replay only.
    replay_prior = recipient[list(base.PRIORS)].to_numpy(float)
    _, other_pools = challenge.assignments("sublibrary_out", other, None)
    all_losses, all_hits, selections = [], [], []
    for rep in range(base.REPEATS):
        within_rng = np.random.default_rng([challenge.NEW_SEED, series_index, rep])
        blocks, pools = challenge.assignments("sublibrary_out", panels, within_rng)
        option_block = np.repeat(blocks, sizes)
        predictions = np.full((n, len(COLUMNS)), np.nan)
        predictions[:, INDEX[CHANCE]] = 0
        for fold in np.unique(blocks):
            held = blocks == fold
            q = np.flatnonzero(option_block == fold)
            excluded = set(basis[held])
            local = order_pool(pools, excluded, within_rng)
            foreign_rng = np.random.default_rng([challenge.NEW_SEED, 18, series_index, rep, int(fold)])
            remote = order_pool(other_pools, excluded, foreign_rng)
            size = min(len(local), len(remote))
            if (size < challenge.BUDGET or set(basis[local]) & excluded or set(other_basis[remote]) & excluded
                    or set(codes[local]) & set(codes[held]) or len(set(basis[local])) != len(local)
                    or len(set(other_basis[remote])) != len(remote)):
                raise ValueError("Invalid support pool, test overlap, or too few independent backbones")
            u, v, weights = design.query_contrasts(panels, held)
            full_plan = select(gram, starts[local], u, v, weights)
            for method in METHODS:
                chosen = starts[local[full_plan[0][method]]]
                scores = predict(gram, replay_prior, q, chosen, y)
                predictions[q, INDEX["b16", method, challenge.BUDGET]] = scores[:, 1]
                if method == PRIMARY:
                    predictions[q, INDEX[FULL]] = scores[:, 0]
            # Restrict both pools to the same number of shuffled backbones before selection.
            for origin, pool, lefts, labels in (("same", local[:size], starts, ids),
                                                ("other", remote[:size], foreign_starts, other_ids)):
                left = lefts[pool]
                if origin == "same" and size == len(local):
                    plans, cov, cross, qvar = full_plan
                else:
                    plans, cov, cross, qvar = select(gram, left, u, v, weights)
                for method in METHODS:
                    order = np.asarray(plans[method], dtype=int)
                    if len(order) != challenge.BUDGET or len(set(order)) != len(order):
                        raise ValueError("Duplicate or missing selections")
                    for budget in BUDGETS:
                        ix = order[:budget]
                        estimates = predict(gram, zero, q, left[ix], y)
                        predictions[q, INDEX[origin, method, budget]] = estimates[:, 0]
                        k = cross[:, ix]
                        matrix = cov[np.ix_(ix, ix)] + base.RIDGE*np.eye(budget)
                        gain = weights @ np.sum(k*np.linalg.solve(matrix, k.T).T, axis=1)
                        baseline = weights @ qvar
                        selections.append(dict(repeat=rep, library=codes[held][0], target_n=int(held.sum()),
                                               origin=origin, method=method, panels=budget, pool=size,
                                               structural_fraction=gain/baseline if baseline > 1e-12 else np.nan,
                                               ids="|".join(labels[pool[ix]])))
        loss, hit = base.outcomes(y[:n], predictions, panels)
        all_losses.append(loss)
        all_hits.append(hit)
        if (rep+1) % 5 == 0:
            print(f"{name} matched source swap {rep+1}/{base.REPEATS}", flush=True)
    choices = pd.DataFrame(selections)
    choices.to_csv(out / f"{name}_selection.csv.gz", index=False)
    curves = choices.assign(weighted=choices.structural_fraction*choices.target_n)
    support = curves.groupby(["origin", "method", "panels"])[["weighted","target_n"]].sum()
    return np.stack(all_losses), np.stack(all_hits), support.weighted / support.target_n


def summarize(name, panels, losses, hits, support, out):
    loss, hit = losses.mean(axis=0), hits.mean(axis=0)
    parents = panels[["group_id", "protocol_id", "backbone_id", "parent_id"]].copy()
    for key, i in INDEX.items():
        label = "_".join(map(str, key))
        parents["loss_" + label] = loss[:, i]
        parents["hit_" + label] = hit[:, i]
    parents.to_csv(out / f"{name}_parents.csv", index=False)
    summary = []
    for method in METHODS:
        for budget in BUDGETS:
            same = INDEX["same", method, budget]
            other = INDEX["other", method, budget]
            diff = loss[:, same] - loss[:, other]
            by_lib = pd.Series(diff).groupby(panels.protocol_id)
            omitted = (diff.sum()-by_lib.sum())/(len(diff)-by_lib.size())
            summary.append(dict(target=name, parents=len(panels), method=method, panels=budget,
                                primary=method == PRIMARY and budget == challenge.BUDGET,
                                same_regret=loss[:, same].mean(), other_regret=loss[:, other].mean(),
                                d_regret=diff.mean(), same_hit=hit[:, same].mean(), other_hit=hit[:, other].mean(),
                                d_hit=(hit[:, same]-hit[:, other]).mean(), uniform_regret=loss[:, INDEX[CHANCE]].mean(),
                                uniform_hit=hit[:, INDEX[CHANCE]].mean(), lower_libraries=int((by_lib.mean() < -base.TOL).sum()),
                                libraries=by_lib.ngroups, omit_min=omitted.min(), omit_max=omitted.max(),
                                d_backbone=pd.Series(diff).groupby(panels.backbone_id).mean().mean(),
                                lower_repeats=int(((losses[:, :, same]-losses[:, :, other]).mean(axis=1) < -base.TOL).sum()),
                                repeats=base.REPEATS, same_variance_fraction=support.at[("same",method,budget)],
                                other_variance_fraction=support.at[("other",method,budget)]))
    archive = pd.read_csv(ARCHIVE)
    old = archive.loc[archive.source.eq(name)].set_index("comparator", verify_integrity=True)
    checks = []
    for method in METHODS:
        reference = old.loc["random" if method == PRIMARY else method]
        prefix = "query_" if method == PRIMARY else "control_"
        for metric, values in (("regret",loss), ("hit",hit)):
            observed = values[:, INDEX["b16",method,challenge.BUDGET]].mean()
            expected = float(reference[prefix + metric])
            checks.append(dict(target=name, method=method, metric=metric, archived=expected, replay=observed,
                               match=bool(np.isclose(observed, expected, atol=1e-7, rtol=0))))
    original = INDEX["b16", PRIMARY, challenge.BUDGET]
    neutral = INDEX[FULL]
    ablation = dict(target=name, panels=challenge.BUDGET, with_prior=loss[:,original].mean(),
                    no_prior=loss[:,neutral].mean(), with_prior_hit=hit[:,original].mean(),
                    no_prior_hit=hit[:,neutral].mean(), d_regret=(loss[:,original]-loss[:,neutral]).mean())
    return summary, checks, ablation


def ly_margins(out):
    """Optional local diagnosis. A changed score margin can preserve every site decision."""
    results = base.ROOT / "external_transfer/external_parents.csv"
    ref = pd.read_csv(results).set_index(["method", "parent"], verify_integrity=True)
    for path in sorted((base.ROOT.parent / "runs").glob("external-transfer_*/summary.json"), reverse=True):
        meta = json.loads(path.read_text(encoding="utf-8"))
        file = path.parent / "transfer_predictions.csv"
        if (meta.get("donor") != "2021_Kelly" or meta.get("panels") != 16
                or meta.get("repeats") != 20 or not file.is_file()):
            continue
        pred = pd.read_csv(file)
        table = pred.pivot(index=["method","parent","repeat"], columns="candidate", values="prediction")
        rows = []
        for parent in ("14a","18a","19a"):
            best = ref.at[("query_trace", parent), "measured_best"]
            alternatives = [parent[:-1] + s for s in ("c","d")]
            alt, = [c for c in alternatives if c != best]
            for method in ("frozen_chem", "query_trace", "contrast_d_opt", "parent_maxmin"):
                block = table.xs((method, parent), level=("method", "parent"))[[best, alt]].sort_index()
                margin = block[best] - block[alt]
                if list(margin.index) != list(range(20)) or not np.isfinite(margin.to_numpy()).all():
                    raise ValueError(f"Missing B_17 predictions in {file}")
                sign = margin.gt(base.TOL).astype(float) + .5*margin.abs().le(base.TOL)
                if not np.isclose(sign.mean(), ref.at[(method,parent),"hit"], atol=1e-7, rtol=0):
                    raise ValueError("B_17 choices do not match the archived Ly parent results")
                if method == "frozen_chem":
                    cold = margin.copy()
                rows.append(dict(parent=parent, method=method, measured_best=best, alternative=alt,
                                 gap=ref.at[(method,parent),"gap"], mean_margin=margin.mean(),
                                 min_margin=margin.min(), max_margin=margin.max(),
                                 mean_change=(margin-cold).mean(), changed_scores=int(((margin-cold).abs() > base.TOL).sum()),
                                 correct=int((margin > base.TOL).sum()), repeats=len(margin)))
        pd.DataFrame(rows).to_csv(out / "ly_margins.csv", index=False)
        return path.parent.name
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()
    out = args.out
    out.mkdir(exist_ok=True, parents=True)
    if len(SOURCES) != 2 or max(BUDGETS) != challenge.BUDGET or base.PRIORS[:2] != ("no_prior","chem_site"):
        raise ValueError("This fixed comparison requires both original B_16 sources and priors")
    summaries, checks, ablations = [], [], []
    with threadpool_limits(limits=args.threads):
        data, archived = base.frozen_inputs()
        sources = []
        for name in SOURCES:
            frame = data.loc[data.source.eq(name)].reset_index(drop=True)
            panels = base.groups(frame, base.SOURCES[name])
            base.verify_cold(panels, frame.variant_y.to_numpy(float), frame[list(base.PRIORS)].to_numpy(float), archived)
            sources.append((frame, panels))
        combined = pd.concat([frame for frame, _ in sources], ignore_index=True)
        backbone = pd.concat([combined[["backbone_id",col]].rename(columns={col:"molecule"})
                              for col in ("parent_id","variant_id")])
        if backbone.groupby("molecule").backbone_id.nunique().gt(1).any():
            raise ValueError("An observed molecule would straddle two backbone IDs")
        gram = base.design_matrix(combined[STRUCTURE])
        first = len(sources[0][0])
        reverse = np.r_[np.arange(first,len(gram)),np.arange(first)]
        for i, name in enumerate(SOURCES):
            matrix = gram if i == 0 else gram[np.ix_(reverse,reverse)]
            results = matched_draws(i, sources[i], sources[1-i], matrix, out)
            rows, replay, ablation = summarize(name, sources[i][1], *results, out)
            summaries.extend(rows)
            checks.extend(replay)
            ablations.append(ablation)
    validation = pd.DataFrame(checks)
    validation.to_csv(out / "b16_replay.csv", index=False)
    pd.DataFrame(ablations).to_csv(out / "prior_ablation.csv", index=False)
    report = pd.DataFrame(summaries)
    report.to_csv(out / "source_swap.csv", index=False)
    matched = int(validation.match.sum())
    lower = int(report.loc[report.primary, "d_regret"].lt(-base.TOL).sum())
    status = "OK" if matched == len(validation) else "REVIEW"
    ly_error = None
    try:
        ly = ly_margins(out)
    except (OSError, ValueError, KeyError, pd.errors.ParserError) as exc:
        # A partial local B_17 folder must not invalidate the independent source swap.
        ly, ly_error = None, str(exc)
        print(f"Local B_17 comparison skipped: {exc}", flush=True)
    files = [Path(__file__), Path(design.__file__), Path(challenge.__file__), Path(base.__file__), ARCHIVE]
    meta = dict(status=status, sources=base.SOURCES, budgets=BUDGETS, methods=METHODS, primary=PRIMARY,
                primary_panels=challenge.BUDGET, seed=challenge.NEW_SEED, repeats=base.REPEATS,
                swap_prior="none", ly_run=ly, ly_error=ly_error, replay=matched, same_lower=lower,
                sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files})
    (out / "summary.json").write_text(json.dumps(meta, indent=2)+"\n", encoding="utf-8")
    print(f"B_SOURCE_SWAP_{status} replay={matched}/{len(validation)} parents={sum(base.SOURCES.values())} "
          f"same_lower={lower}/2 ly={'3/3' if ly else 'unavailable'}", flush=True)


if __name__ == "__main__":
    main()
