"""B_15. Benchmark B_14 at fixed cost against structure-aware selection controls."""
import argparse
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import rdFingerprintGenerator
from threadpoolctl import threadpool_limits

import support_design as b


BUDGET = b.PRIMARY
NEW_SEED = 20261212
REGIMES = ("backbone_replay", "sublibrary_out")
STRATEGIES = ("coverage", "random", "parent_maxmin", "contrast_d_opt", "quota_random")
NAMES = (*STRATEGIES, "frozen_chem", "coverage_no_prior", "coverage_explicit", "coverage_CycDelta")
REFERENCE = b.ROOT / "support_design/paired_effects.csv"


def parent_similarity(frame, panels):
    fp = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)
    parents = frame.parent_smiles.to_numpy()[panels.left.to_numpy()]
    rows = [fp.GetFingerprint(Chem.MolFromSmiles(s)) for s in parents]
    return np.asarray([DataStructs.BulkTanimotoSimilarity(v, rows) for v in rows])


def farthest(sim):
    # Uniform first panel by the shared pool permutation. Later ties use that order.
    choices = [0]
    nearest = sim[0].copy()
    for _ in range(1, BUDGET):
        nearest[choices] = np.inf
        j = int(np.argmin(nearest))
        choices.append(j)
        nearest = np.maximum(nearest, sim[j])
    return choices


def sequential(cov, trace):
    cov = cov.copy()
    choices = []
    for _ in range(BUDGET):
        diag = np.diag(cov)
        gain = np.einsum("ij,ij->i", cov, cov) / (b.RIDGE + diag) if trace else diag.copy()
        gain[choices] = -np.inf
        j = int(np.argmax(gain))
        choices.append(j)
        col = cov[:, j].copy()
        cov -= np.outer(col, col) / (b.RIDGE + cov[j, j])
    return choices


def matched_random(order, coverage, protocols, rng):
    """Randomize panel identity while keeping coverage's counts by sublibrary."""
    queues = defaultdict(list)
    for i in rng.permutation(order):
        queues[protocols[i]].append(i)
    return np.asarray([queues[protocols[i]].pop() for i in coverage], dtype=int)


def select(order, starts, protocols, sim, gram, rng):
    if len(order) < BUDGET:
        raise ValueError(f"Only {len(order)} admissible calibration backbones. No smaller budget substituted.")
    l = starts[order]
    r = l + 1
    cov = (gram[np.ix_(l, l)] + gram[np.ix_(r, r)]
           - gram[np.ix_(l, r)] - gram[np.ix_(r, l)])
    coverage = order[sequential(cov, True)]
    plans = dict(coverage=coverage, random=order[:BUDGET],
                 parent_maxmin=order[farthest(sim[np.ix_(order, order)])],
                 contrast_d_opt=order[sequential(cov, False)],
                 quota_random=matched_random(order, coverage, protocols, rng))
    if Counter(protocols[coverage]) != Counter(protocols[plans["quota_random"]]):
        raise ValueError("Mismatched sublibrary quotas")
    return plans


def assignments(regime, panels, rng):
    if regime == "backbone_replay":
        return b.backbone_split(panels, rng)
    binary = panels.loc[panels["size"].eq(2)]
    pools = {bb: part.index.to_numpy() for bb, part in binary.groupby("backbone_id")}
    # A query is an entire sublibrary. Anything on its backbones is also
    # ineligible for calibration, even when measured in a different sublibrary.
    block = pd.factorize(panels.protocol_id, sort=True)[0]
    return block, pools


def run_repetition(idx, regime, rep, panels, gram, sim, prior, y, selections):
    replay = regime == "backbone_replay"
    rng = np.random.default_rng([b.SEED if replay else NEW_SEED, idx, rep])
    blocks, pools = assignments(regime, panels, rng)
    sizes = panels["size"].to_numpy()
    starts = panels.left.to_numpy()
    codes = panels.protocol_id.to_numpy()
    bases = panels.backbone_id.to_numpy()
    group_ids = panels.group_id.to_numpy()
    site_blocks = np.repeat(blocks, sizes)
    predicted = np.full((len(y), len(NAMES)), np.nan)
    seen = np.zeros(len(y), dtype=int)
    for fold in np.unique(blocks):
        q = np.flatnonzero(site_blocks == fold)
        test = blocks == fold
        excluded = set(bases[test])
        query_libraries = set(codes[test])
        candidates = [rng.choice(ix) for bb, ix in pools.items() if bb not in excluded]
        order = rng.permutation(np.asarray(candidates, dtype=int))
        if (len(set(bases[order])) != len(order) or set(bases[order]) & excluded
                or not np.all(sizes[order] == 2) or (not replay and set(codes[order]) & query_libraries)):
            raise ValueError("Invalid calibration pool or shared test backbone/sublibrary")
        extra = np.random.default_rng([NEW_SEED, idx, rep, int(fold), 77, int(replay)])
        plans = select(order, starts, codes, sim, gram, extra)
        seen[q] += 1
        predicted[q, len(STRATEGIES)] = prior[q, 1]
        for j, name in enumerate(STRATEGIES):
            selected = plans[name]
            if len(set(selected)) != BUDGET or not set(selected) <= set(order):
                raise ValueError("Duplicate selection or out-of-pool panel")
            left = starts[selected]
            right = left + 1
            obs = y[left] - y[right]
            pred = b.adjust(gram, prior, q, left, right, obs)
            predicted[q, j] = pred[:, 1]  # Identical chem_site prior for all five designs.
            if name == "coverage":
                predicted[q, len(STRATEGIES)+1:] = pred[:, [0, 2, 3]]
            selections.append(dict(regime=regime, repeat=rep, fold=int(fold), method=name,
                                   query_library="|".join(sorted(query_libraries)) if not replay else "",
                                   query_parents=int(test.sum()), pool=len(order),
                                   support_libraries=len(set(codes[selected])),
                                   ordered_group_ids="|".join(group_ids[selected])))
    if not np.all(seen == 1):
        raise ValueError("Each option must be held out once per repetition")
    loss, hit = b.outcomes(y, predicted, panels)
    return loss, hit, blocks


def paired_report(source, regime, panels, losses, hits, out):
    # Average over the repeated support draws for each query parent first.
    x = losses.mean(axis=0)
    h = hits.mean(axis=0)
    by = panels[["protocol_id", "backbone_id", "parent_id", "group_id"]].copy()
    summaries, libraries = [], []
    for j, name in enumerate(NAMES):
        by["loss_" + name] = x[:, j]
        by["hit_" + name] = h[:, j]
        if j == 0:
            continue
        d = x[:, 0] - x[:, j]
        dh = h[:, 0] - h[:, j]
        draws = (losses[:, :, 0] - losses[:, :, j]).mean(axis=1)
        frame = panels[["protocol_id", "backbone_id"]].assign(diff=d, hit_diff=dh)
        groups = frame.groupby("protocol_id")
        means = groups["diff"].mean()
        if len(means) < 2:
            raise ValueError("Expected more than one query sublibrary")
        delete_one = (d.sum() - groups["diff"].sum()) / (len(d) - groups.size())
        for library, g in groups:
            libraries.append(dict(comparator=name, sublibrary=library, parents=len(g),
                                  backbones=g.backbone_id.nunique(), d_regret=g["diff"].mean(),
                                  d_hit=g.hit_diff.mean(), d_regret_without_query_library=delete_one.loc[library]))
        summaries.append(dict(source=source, regime=regime, comparator=name,
                              primary=(regime == "sublibrary_out" and name == "parent_maxmin"),
                              panels=BUDGET, query_parents=len(d), sublibraries=len(means),
                              coverage_regret=x[:, 0].mean(), control_regret=x[:, j].mean(),
                              d_regret=d.mean(), coverage_hit=h[:, 0].mean(), control_hit=h[:, j].mean(),
                              d_hit=dh.mean(), d_backbone=frame.groupby("backbone_id")["diff"].mean().mean(),
                              d_sublibrary=means.mean(), lower_libraries=int((means < -b.TOL).sum()),
                              lower_repeats=int((draws < -b.TOL).sum()), repeats=len(draws),
                              omit_min=delete_one.min(), omit_max=delete_one.max()))
    by.to_csv(out / f"{source}_{regime}_parents.csv", index=False)
    pd.DataFrame(libraries).to_csv(out / f"{source}_{regime}_libraries.csv", index=False)
    return summaries


def run_series(i, source, data, archive, out):
    frame = data.loc[data.source.eq(source)].reset_index(drop=True)
    panels = b.groups(frame, b.SOURCES[source])
    y, prior = frame.variant_y.to_numpy(float), frame[list(b.PRIORS)].to_numpy(float)
    b.verify_cold(panels, y, prior, archive)
    sim = parent_similarity(frame, panels)
    gram = b.design_matrix(frame[["parent_smiles", "variant_smiles", "parent_n_idx", "pair_id"]])
    selections, summaries, metrics = [], [], []
    for regime in REGIMES:
        runs = []
        split = panels[["group_id", "parent_id", "backbone_id", "protocol_id"]].copy()
        for rep in range(b.REPEATS):
            loss, hit, block = run_repetition(i, regime, rep, panels, gram, sim, prior, y, selections)
            runs.append((loss, hit))
            split[f"repeat_{rep}"] = block
            metrics.extend(dict(regime=regime, repeat=rep, method=key, regret=loss[:, j].mean(),
                                hit=hit[:, j].mean()) for j, key in enumerate(NAMES))
            if (rep + 1) % 5 == 0:
                print(f"{source} {regime} {rep+1}/{b.REPEATS}", flush=True)
        split.to_csv(out / f"{source}_{regime}_queries.csv", index=False)
        losses = np.stack([x[0] for x in runs])
        hits = np.stack([x[1] for x in runs])
        summaries.extend(paired_report(source, regime, panels, losses, hits, out))
    pd.DataFrame(selections).to_csv(out / f"{source}_selections.csv.gz", index=False)
    pd.DataFrame(metrics).to_csv(out / f"{source}_by_repeat.csv", index=False)
    return summaries


def check_replay(summary, out):
    ref = pd.read_csv(REFERENCE)
    expected = ref.loc[ref.primary.eq(True) & ref.panels.eq(BUDGET)].set_index("source", verify_integrity=True)
    replay = summary.loc[summary.regime.eq("backbone_replay") & summary.comparator.eq("random")]
    found = replay.set_index("source", verify_integrity=True)
    if set(found.index) != set(expected.index) or set(found.index) != set(b.SOURCES):
        raise ValueError("Incomplete B_14 reference")
    checks = []
    for source in b.SOURCES:
        for new, old in [("coverage_regret", "coverage_chem_regret"), ("coverage_hit", "coverage_chem_hit"),
                         ("control_regret", "control_regret"), ("control_hit", "control_hit"),
                         ("d_backbone", "d_backbone_regret"), ("lower_repeats", "lower_repeats")]:
            a, c = found.at[source, new], expected.at[source, old]
            checks.append(dict(source=source, metric=new, replay=a, original=c,
                               match=np.isclose(a, c, atol=1e-7, rtol=0)))
    result = pd.DataFrame(checks)
    result.to_csv(out / "replay_check.csv", index=False)
    return int(result["match"].sum()), len(checks)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--threads", type=int, default=2)
    a = p.parse_args()
    a.out.mkdir(exist_ok=True, parents=True)
    if a.threads < 1:
        p.error("Set --threads to a positive integer")
    if b.PRIORS != ("no_prior", "chem_site", "explicit_edit", "CycDelta_matched_refit") or BUDGET != 16:
        raise ValueError("Expected B_14 frozen priors and budget")
    rows = []
    with threadpool_limits(limits=a.threads):
        data, archive = b.frozen_inputs()
        for i, source in enumerate(b.SOURCES):
            rows.extend(run_series(i, source, data, archive, a.out))
    result = pd.DataFrame(rows)
    matched, n = check_replay(result, a.out)
    result["replay_ok"] = matched == n
    result.to_csv(a.out / "challenge.csv", index=False)
    focus = result.loc[result.primary]
    if len(focus) != len(b.SOURCES):
        raise ValueError("Missing planned comparisons")
    status = "OK" if matched == n else "REVIEW"
    files = [Path(__file__), Path(b.__file__), REFERENCE]
    meta = dict(stage="support_challenge", status=status, replay_matched=matched, replay_checks=n,
                versions=dict(rdkit=rdBase.rdkitVersion, numpy=np.__version__, pandas=pd.__version__),
                sha256={f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in files},
                archived_blobs=b.ARCHIVE, budgets_per_fold=dict(panels=BUDGET, variants=2*BUDGET),
                seed=NEW_SEED, replay_seed=b.SEED, repeats=b.REPEATS, ridge=b.RIDGE,
                primary="coverage minus parent_maxmin regret, chem_site, sublibrary_out, by source",
                note="Repeated draws share panels. Query deletion summaries keep fitted calibration sets fixed.")
    (a.out / "summary.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    for r in focus.itertuples():
        print(f"{r.source} coverage minus parent MaxMin: loss={r.d_regret:+.6f} hit={r.d_hit:+.6f}")
    msg = (f"B_SUPPORT_CHALLENGE_{status} replay={matched}/{n} sources={len(focus)} "
           f"parents={sum(b.SOURCES.values())} panels={BUDGET} lower_vs_maxmin={int((focus.d_regret < -b.TOL).sum())}/{len(focus)}")
    if status == "REVIEW":
        raise SystemExit(msg + " (see replay_check.csv)")
    print(msg)


if __name__ == "__main__":
    main()
