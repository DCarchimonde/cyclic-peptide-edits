"""Reproduce the pre-specified AMLB cross-domain evaluation with archived data."""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

import panel_allocation as pa

COMMIT = "43a87ff4c44f847f5c785ca1c8714c8e9ddfb7f0"
URL = "https://raw.githubusercontent.com/PGijsbers/amlb-results/" + COMMIT + "/data/"
EXPECTED = {
    "metadata.csv": "0ba684ba778794b316f384a286dc41c9ce4c5c5d678f876032249c4de68d8f04",
    "amlb_2021Q3.csv": "3d48f5b8ffa836c34fd9741d970ab64704f945bdbe957b053577a1bd9ff4725c",
    "amlb_2023Q2.csv": "a2b2f50a9938d42819cadb8666932eea7191de2c22042499f4851c6d278a6622",
}
RELEASES = ("2021Q3", "2023Q2")
AG, AS, RF, TRF = ("AutoGluon_benchmark", "autosklearn2", "RandomForest", "TunedRandomForest")
OPTIONS = {RELEASES[0]: (AG, AS, RF, TRF), RELEASES[1]: (AG, RF)}
RIDGE = 0.25
TOL = 1e-7
MAX_BUDGET = 8
COLUMNS = ["id", "task", "constraint", "fold", "framework", "type", "acc", "duration", "version"]


def getfile(cache, name, download=False):
    path = Path(cache) / name
    if not path.exists():
        if not download:
            raise FileNotFoundError(f"Missing {path}. Run with --download or supply the pinned inputs.")
        for attempt in range(3):
            try:
                with urllib.request.urlopen(URL + name, timeout=90) as stream:
                    raw = stream.read()
                if hashlib.sha256(raw).hexdigest() != EXPECTED[name]:
                    raise ValueError(f"Checksum mismatch in download of {name}")
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(raw)
                break
            except OSError:
                if attempt == 2:
                    raise
                time.sleep(2 ** attempt)
    if hashlib.sha256(path.read_bytes()).hexdigest() != EXPECTED[name]:
        raise ValueError(f"Checksum mismatch in local cache for {name}")
    return path


def read_records(cache, release, download=False):
    f = pd.read_csv(getfile(cache, f"amlb_{release}.csv", download), usecols=COLUMNS)
    f = f[f.type.isin(["binary", "multiclass"]) & (f.constraint == "1h8c_gp3")]
    tasks = f[["id", "task"]].drop_duplicates().copy()
    tasks["name"] = tasks.task.str.replace("numerai28_6", "numerai28.6", regex=False).str.lower()
    meta = pd.read_csv(getfile(cache, "metadata.csv", download))
    meta["name"] = meta.name.str.lower()
    m = tasks.merge(meta, on="name", how="left", validate="1:1")
    if len(m) != 71 or m.id.nunique() != 71 or m.did.nunique() != 71 or m.uploader.isna().any():
        raise ValueError("Unexpected or ambiguous metadata join")
    m = m.sort_values(["uploader", "did"]).reset_index(drop=True)
    return m, f


def build_design(m):
    """Use only task metadata. Neither accuracy nor duration enters this function."""
    n, p = m.NumberOfInstances, m.NumberOfFeatures
    x = np.column_stack([np.log(n), np.log(p), np.log(m.NumberOfClasses),
                         m.NumberOfSymbolicFeatures / p, m.NumberOfMissingValues / (n * p)])
    sizes = m.groupby("uploader", sort=True).size().cumsum()
    cut = (sizes - len(m) / 2).abs().idxmin()
    ref = m.uploader.to_numpy() <= cut
    if (cut != 869 or ref.sum() != 36 or not np.all(ref[:36])
            or not np.isfinite(x).all() or not np.all((x[:, 3:] >= 0.) & (x[:, 3:] <= 1.))):
        raise ValueError("Unexpected split or metadata")
    mu, sigma = x[ref].mean(axis=0), x[ref].std(axis=0)
    z = (x - mu) / np.where(sigma > 0, sigma, 1.)
    d = z[:, None, :] - z[None, :, :]
    K = np.kron(np.exp(-.5 * np.mean(d ** 2, axis=-1)), np.eye(2))
    S = np.kron(np.exp(-np.mean(np.abs(d), axis=-1)), np.eye(2))
    return dict(K=K, S=S, reference_mask=ref, pairs=np.arange(2*len(m)).reshape(-1, 2),
                did=m.did.to_numpy(), uploader=m.uploader.to_numpy(), mu=mu, sigma=sigma, z=z)


def get_orders(K, S, pairs, reference_mask):
    """The three nested designs are fixed before attaching the accuracy records."""
    refs, queries = pairs[reference_mask], pairs[~reference_mask]
    ids = np.arange(len(refs))
    order, coefficient = pa.allocate(K, S, np.zeros((len(K), 1)), refs, ids, queries, refs,
                                     k=MAX_BUDGET, ridge=RIDGE)
    if coefficient != 0.:
        raise ValueError("Unexpected nonzero bonus")
    a, b = refs.T
    cols = K[:, a] - K[:, b]
    gram = cols[a] - cols[b] + RIDGE * np.eye(len(refs))
    greedy = []
    for _ in range(MAX_BUDGET):
        candidates = np.setdiff1d(ids, greedy).astype(int)
        pivots = gram[candidates, candidates].copy()
        if greedy:
            block = gram[np.ix_(greedy, greedy)]
            cross = gram[np.ix_(greedy, candidates)]
            pivots -= (cross * np.linalg.solve(block, cross)).sum(axis=0)
        greedy.append(int(candidates[pivots.argmax()]))
    exchange = pa._order(gram, np.zeros_like(gram), np.zeros(len(refs)), ids, MAX_BUDGET, 0.)
    return {"agreement": order, "greedy": np.asarray(greedy), "exchange": exchange}


def option_cube(m, records, frameworks):
    cubes, counts = [], {}
    for option in frameworks:
        all_rows = records[records.framework == option]
        f = all_rows[all_rows.acc.notna()]
        counts[option] = {"versions": sorted(f.version.astype(str).unique().tolist()),
                          "included": len(f), "missing_accuracy": len(all_rows)-len(f)}
        if len(f) != 710 or f.duplicated(["id", "fold"]).any():
            raise ValueError(f"{option} lacks unique records on all ten folds")
        cols = [f.pivot(index="id", columns="fold", values=v).loc[m.id, list(range(10))].to_numpy()
                for v in ("acc", "duration")]
        cubes.append(np.stack(cols))
    acc, durations = np.stack(cubes, axis=2)
    if (not np.isfinite(acc).all() or not np.isfinite(durations).all() or
            (acc < 0).any() or (acc > 1).any() or (durations <= 0).any()):
        raise ValueError("Invalid recorded values")
    return acc, durations, counts


def from_cube(design, orders, acc, durations, reverse=False):
    # Input arrays have axes dataset, option, fold. Accuracy stays on the 0–1 scale.
    source, target = slice(0, 5), slice(5, 10)
    if reverse:
        source, target = target, source
    return dict(**design, order=orders["agreement"], greedy=orders["greedy"],
                exchange=orders["exchange"], y=acc[..., source].mean(-1).ravel(),
                y_eval=acc[..., target].mean(-1).ravel(), y_all=acc.mean(-1).ravel(),
                seconds=durations[..., source].sum(-1).ravel(),
                seconds_eval=durations[..., target].sum(-1).ravel())


def load_amlb(cache, *, download=False, release="2021Q3", frameworks=None, reverse=False):
    """Return the same arrays as the optional local NPZ, with order indices into pairs."""
    frameworks = frameworks or OPTIONS[release][:2]
    if len(frameworks) != 2 or len(set(frameworks)) != 2 or not set(frameworks) <= set(OPTIONS[release]):
        raise ValueError("Select two distinct covered frameworks from one release")
    m, records = read_records(cache, release, download)
    design = build_design(m)
    orders = get_orders(*(design[k] for k in ("K", "S", "pairs", "reference_mask")))
    acc, durations, _ = option_cube(m, records, frameworks)
    return from_cube(design, orders, acc, durations, reverse)


def choose(gap):
    """Probability of choosing the first option, with equal splitting of ties."""
    return np.where(gap > TOL, 1., np.where(gap < -TOL, 0., .5))


def panel_rule(K, observed, gaps, queries):
    scores = pa.decode(K, observed, gaps, query_indices=queries.ravel(), ridge=RIDGE).reshape(-1, 2)
    return choose(scores[:, 0] - scores[:, 1])


def score(probability, evaluation):
    """Keep unrounded mean losses. Use tolerance for winner membership only."""
    prob = np.asarray(probability)
    gap = evaluation[:, 0] - evaluation[:, 1]
    regret = 100 * (prob * np.maximum(-gap, 0.) + (1.-prob) * np.maximum(gap, 0.))
    hit = prob * (gap >= -TOL) + (1.-prob) * (gap <= TOL)
    return regret, hit


def evaluate(d):
    refs = d["pairs"][d["reference_mask"]]
    targets = d["pairs"][~d["reference_mask"]]
    target_uploader = d["uploader"][~d["reference_mask"]]
    groups = np.unique(target_uploader)
    orders = {"agreement": d["order"], "greedy": d["greedy"], "exchange": d["exchange"]}
    records = []
    for k in range(1, MAX_BUDGET+1):
        policies = {"uniform": (.5, 0.), "always_first": (1., 0.), "always_second": (0., 0.)}
        for name, order in orders.items():
            panel = refs[order[:k]]
            y = d["y"][panel]
            gap = y[:, 0] - y[:, 1]
            elapsed = d["seconds"][panel].sum() / 3600
            policies[name] = (panel_rule(d["K"], panel, gap, targets), elapsed)
            policies[name + "_global"] = (choose(gap.mean()), elapsed)
        # Only this separate scenario can purchase target results.
        direct_y = d["y"][targets]
        p = choose(direct_y[:, 0] - direct_y[:, 1])
        policies["random_direct"] = (.5 + k/len(targets) * (p - .5),
                                     k * d["seconds"][targets].sum(axis=1).mean() / 3600)
        # Outcomes in the second half enter only here.
        for name, (prob, hours) in policies.items():
            regret, hit = score(prob, d["y_eval"][targets])
            for uid in groups:
                sub = target_uploader == uid
                records.append(dict(budget=k, method=name, uploader=int(uid), count=int(sub.sum()),
                                    regret_pp=regret[sub].mean(), hit=hit[sub].mean(), hours=hours,
                                    first=np.broadcast_to(prob, sub.shape)[sub].mean()))
    return pd.DataFrame(records)


def summarize(g):
    losses, weights = g.regret_pp.to_numpy(), g["count"].to_numpy()
    loo = (np.dot(losses, weights) - losses*weights) / (weights.sum() - weights)
    return dict(regret_pp=np.average(losses, weights=weights), hit=np.average(g.hit, weights=weights),
                choose_first=np.average(g["first"], weights=weights), hours=g.hours.mean(),
                group_regret_pp=losses.mean(), group_hit=g.hit.mean(),
                loo_min_pp=loo.min(), loo_max_pp=loo.max())


def sensitivity(m, d):
    """Supplementary checks outside the locked protocol, restricted to the primary endpoint.

    Force each of the 36 tied first pivots for D-opt once. Exchange can replace the
    first pivot. Random orders draw without replacement. Average over eight budgets.
    """
    ref, query = d["pairs"][d["reference_mask"]], d["pairs"][~d["reference_mask"]]
    ids = np.arange(len(ref))
    a, b = ref.T
    cols = d["K"][:, a] - d["K"][:, b]
    gram = cols[a] - cols[b] + RIDGE * np.eye(len(ref))
    rng = np.random.default_rng(68231)
    plans = {"greedy_first": [], "exchange_first": [],
             "random": [rng.permutation(ids)[:MAX_BUDGET] for _ in range(1024)]}
    for first in ids:
        perm = np.r_[first, ids[ids != first]]
        g = gram[np.ix_(perm, perm)]
        chosen = [0]
        for _ in range(1, MAX_BUDGET):
            candidates = np.setdiff1d(ids, chosen)
            cross = g[np.ix_(chosen, candidates)]
            pivots = g[candidates, candidates] - (cross * np.linalg.solve(
                g[np.ix_(chosen, chosen)], cross)).sum(axis=0)
            chosen.append(int(candidates[pivots.argmax()]))
        plans["greedy_first"].append(perm[chosen])
        exchanged = pa._order(g, np.zeros_like(g), np.zeros(len(ids)), ids, MAX_BUDGET, 0.)
        plans["exchange_first"].append(perm[exchanged])
    if not (np.array_equal(plans["greedy_first"][0], d["greedy"]) and
            np.array_equal(plans["exchange_first"][0], d["exchange"])):
        raise ValueError("Primary D-opt plan differs from identity permutation")
    rows = []
    for name, orders in plans.items():
        order_rows = []
        for order in orders:
            results = []
            for k in range(1, MAX_BUDGET+1):
                panel = ref[order[:k]]
                gap = d["y"][panel[:, 0]] - d["y"][panel[:, 1]]
                prob = panel_rule(d["K"], panel, gap, query)
                loss, hit = score(prob, d["y_eval"][query])
                results.append([loss.mean(), hit.mean(), d["seconds"][panel].sum()/3600])
            order_rows.append(np.mean(results, axis=0))
        losses, hits, hours = np.array(order_rows).T
        rows.append(dict(method=name, n=len(losses), regret_pp=losses.mean(),
                         min_regret_pp=losses.min(), max_regret_pp=losses.max(),
                         hit=hits.mean(), hours=hours.mean()))
    return pd.DataFrame(rows)


def export(df, out, filename):
    df.to_csv(out / filename, float_format="%.10f", index=False, lineterminator="\n")


def run(cache, out, download=False, npz=None, extra=True):
    from itertools import combinations
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    audit = dict(input_sha256=EXPECTED, code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                 allocation_sha256=hashlib.sha256(Path(pa.__file__).read_bytes()).hexdigest(),
                 environment=dict(python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__),
                 counts={}, orders={}, forward_acquisition_folds=list(range(5)), forward_scoring_folds=list(range(5, 10)))
    summaries, bybudget, primary_groups = [], [], None
    for release, options in OPTIONS.items():
        m, records = read_records(cache, release, download)
        design = build_design(m)
        orders = get_orders(*(design[k] for k in ("K", "S", "pairs", "reference_mask")))
        acc, durations, audit["counts"][release] = option_cube(m, records, options)
        if release == RELEASES[0]:
            task_alignment = m[["id", "did", "uploader"]].copy()
            ref, z = design["reference_mask"], design["z"]
            audit["orders"] = {k: order.tolist() for k, order in orders.items()}
            audit["selected_dataset_ids"] = {k: design["did"][v].tolist() for k, v in orders.items()}
            audit["group_size"] = {str(k): int(v) for k, v in m.groupby("uploader").size().items()}
            audit["reference_uploaders"] = np.unique(design["uploader"][ref]).tolist()
            audit["task_alignment_sha256"] = hashlib.sha256(
                task_alignment.to_csv(index=False, lineterminator="\n").encode()).hexdigest()
            audit["reference_mean"] = design["mu"].tolist()
            audit["reference_sd"] = design["sigma"].tolist()
            for role, idx in (("reference", ref), ("target", ~ref)):
                audit[role + "_zmin"] = z[idx].min(axis=0).tolist()
                audit[role + "_zmax"] = z[idx].max(axis=0).tolist()
            audit["target_outside_reference_coordinate_range"] = int(
                np.any((z[~ref] < z[ref].min(axis=0)) | (z[~ref] > z[ref].max(axis=0)), axis=1).sum())
        elif not task_alignment.equals(m[["id", "did", "uploader"]]):
            raise ValueError("Task identifiers differ between releases")
        for i, j in combinations(range(len(options)), 2):
            for reverse in (False, True):
                d = from_cube(design, orders, acc[:, [i, j]], durations[:, [i, j]], reverse)
                scenario = dict(release=release, first_option=options[i], second_option=options[j],
                                acquisition="5-9" if reverse else "0-4")
                primary = release == RELEASES[0] and i == 0 and j == 1 and not reverse
                if primary and npz:
                    np.savez(npz, **d)
                rows = evaluate(d)
                avg = rows.groupby(["method", "uploader", "count"], as_index=False)[
                    ["regret_pp", "hit", "hours", "first"]].mean()
                for name, g in avg.groupby("method"):
                    summaries.append(dict(**scenario, method=name, **summarize(g)))
                if primary:
                    primary_groups = avg
                    for (k, name), g in rows.groupby(["budget", "method"]):
                        bybudget.append(dict(budget=k, method=name, **summarize(g)))
                    if extra:
                        export(sensitivity(m, d), out, "supplementary_orders.csv")
    summary = pd.DataFrame(summaries)
    export(summary, out, "summary.csv")
    export(pd.DataFrame(bybudget), out, "primary_by_budget.csv")
    export(primary_groups, out, "primary_by_uploader.csv")
    (out / "audit.json").write_text(json.dumps(audit, sort_keys=True, indent=2) + "\n")
    print("Input SHA-256 verified for", ", ".join(EXPECTED))
    print("Methods × comparisons × directions:", len(summary))
    print("Reference pair positions:", audit["orders"])
    print(summary.iloc[:10][["method", "regret_pp", "hit", "hours", "group_regret_pp"]].to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--npz", type=Path, help="Optional local preprocessed input")
    parser.add_argument("--skip-extra", action="store_true", help="Skip exploratory order checks")
    args = parser.parse_args()
    run(args.cache, args.out, args.download, args.npz, not args.skip_extra)
