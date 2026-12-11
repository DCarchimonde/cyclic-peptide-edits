"""B_14. Select binary calibration panels, then predict sites on other backbones."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, rdBase
from rdkit.Chem import rdFingerprintGenerator
from sklearn.feature_extraction import DictVectorizer
from sklearn.preprocessing import normalize
from threadpoolctl import threadpool_limits

from edit_metrics import TOL

ROOT = Path(__file__).resolve().parents[1] / "results"
ARCHIVE = {
    "pairs/edits.csv": "16443a88613e4e9fdc0338b0badfc89e9e88b350",
    "model/series_sensitivity/out_of_series_predictions.csv": "3c193f574272079a7362136753af359273c58b07",
    "references_series/cycdelta/matched_outer_predictions.csv": "2c97b48ce1314214fa408d421d34e05c3c099bf8",
    "references_series/comparison_per_parent.csv": "72a8a8c3fd4441aa06aeb740aa25fa37c6c3a4fc",
}
SOURCES = {"2020_Townsend": 636, "2021_Kelly": 458}
PRIORS = ("no_prior", "chem_site", "explicit_edit", "CycDelta_matched_refit")
POLICIES = ("random", "coverage")
BUDGETS = (4, 16, 32)
PRIMARY = 16
SEED, REPEATS, FOLDS, RIDGE = 20261211, 20, 5, 0.25


def frozen_inputs():
    # Git blob IDs of the four inputs on the parent commit. Accept CRLF checkouts.
    tables = []
    for relative, expected in ARCHIVE.items():
        path = ROOT / relative
        raw = path.read_bytes()
        lf = raw.replace(b"\r\n", b"\n")
        variants = (raw, lf, lf.replace(b"\n", b"\r\n"))
        if not any(hashlib.sha1(b"blob %d\0" % len(b) + b).hexdigest() == expected for b in variants):
            raise ValueError(f"Re-extract the frozen input from the GitHub ZIP: {relative}")
        tables.append(pd.read_csv(path))
    edits, native, reference, archived = tables
    models = pd.concat([native[native.model.isin(PRIORS[1:3])],
                        reference[reference.model.eq(PRIORS[3])]], ignore_index=True)
    scores = models.pivot(index="pair_id", columns="model", values="pred_delta")
    if len(scores) != 4272 or set(scores) != set(PRIORS[1:]) or not np.isfinite(scores.to_numpy()).all():
        raise ValueError("The three archived outer-fold forecasts must cover the same 4,272 options")
    frame = edits.merge(scores.reset_index(), on="pair_id", validate="one_to_one").assign(no_prior=0.0)
    n = frame.groupby("group_id").pair_id.transform("size")
    if len(frame) != len(scores) or not n.eq(frame.n_measured_sites).all():
        raise ValueError("Partial or unknown option set in the series-out predictions")
    frame = frame.loc[n.ge(2)].sort_values(["source", "group_id", "pair_id"])
    if frame.parent_id.nunique() != 1103 or frame.group_id.nunique() != 1103:
        raise ValueError("The common benchmark requires one full panel per rankable parent")
    return frame, archived


def design_matrix(frame):
    # Structural inputs only. Keep the difference of whole-graph counts signed.
    parent_fp = rdFingerprintGenerator.GetMorganGenerator(radius=2, includeChirality=True)
    change_fp = rdFingerprintGenerator.GetMorganGenerator(radius=3, includeChirality=True)
    site_fp = rdFingerprintGenerator.GetMorganGenerator(radius=6, includeChirality=True,
                                                       includeRedundantEnvironments=True)
    parents, changes, sites = [], [], []
    for r in frame.itertuples():
        p, v = Chem.MolFromSmiles(r.parent_smiles), Chem.MolFromSmiles(r.variant_smiles)
        atom = int(r.parent_n_idx)
        if p is None or v is None or p.GetAtomWithIdx(atom).GetAtomicNum() != 7:
            raise ValueError(f"Invalid mapped nitrogen for {r.pair_id}")
        parents.append(parent_fp.GetSparseCountFingerprint(p).GetNonzeroElements())
        a = change_fp.GetSparseCountFingerprint(p).GetNonzeroElements()
        b = change_fp.GetSparseCountFingerprint(v).GetNonzeroElements()
        changes.append({k: b.get(k, 0) - a.get(k, 0) for k in a.keys() | b.keys()
                        if b.get(k, 0) != a.get(k, 0)})
        sites.append(site_fp.GetSparseCountFingerprint(p, fromAtoms=[atom]).GetNonzeroElements())

    def cosine(rows):
        # Indexing sparse identifiers adds no frequency weights or fitted scaling.
        x = normalize(DictVectorizer().fit_transform([{str(k): v for k, v in r.items()} for r in rows]))
        return (x @ x.T).toarray()

    return 0.5 * (cosine(changes) + cosine(sites)) * (0.5 + 0.5 * cosine(parents))


def groups(frame, expected):
    ids = ["source", "series_id", "parent_id", "backbone_id", "protocol_id"]
    by = frame.groupby("group_id", sort=False)
    if (frame[ids].isna().any().any() or by[ids].nunique().ne(1).any().any()
            or frame.series_id.nunique() != 1 or frame.parent_id.nunique() != expected
            or by.ngroups != expected or frame.duplicated(["group_id", "variant_id"]).any()
            or not np.isfinite(frame.variant_y.to_numpy()).all()):
        raise ValueError("Invalid measured panels or changed source size")
    endpoints = pd.concat([frame[["backbone_id", col]].rename(columns={col: "molecule"})
                           for col in ("parent_id", "variant_id")])
    if endpoints.groupby("molecule").backbone_id.nunique().gt(1).any():
        raise ValueError("A molecule would straddle de-N-methylated backbones")
    panels = by[ids].first().reset_index()
    panels["size"] = by.size().to_numpy()
    panels["left"] = panels["size"].cumsum() - panels["size"]
    return panels


def backbone_split(panels, rng):
    binary = panels.loc[panels["size"].eq(2)]
    pools = {b: g.index.to_numpy() for b, g in binary.groupby("backbone_id")}
    other = sorted(set(panels.backbone_id) - set(pools))
    folds = {}
    for keys in (sorted(pools), other):
        for i, key in enumerate(rng.permutation(keys)):
            folds[str(key)] = i % FOLDS
    return panels.backbone_id.map(folds).to_numpy(dtype=int), pools


def choose_panels(panels, pools, block, fold, gram, rng):
    # Choice is blind to PAMPA and prediction errors. The query structures do
    # not enter the design objective. One binary panel per calibration backbone.
    candidates = [rng.choice(ix) for ix in pools.values() if block[ix[0]] != fold]
    order = rng.permutation(np.asarray(candidates, dtype=int))
    if len(order) < max(BUDGETS):
        raise ValueError(f"Only {len(order)} distinct binary support backbones")
    l = panels.left.to_numpy()[order]
    r = l + 1
    cov = (gram[np.ix_(l, l)] + gram[np.ix_(r, r)]
           - gram[np.ix_(l, r)] - gram[np.ix_(r, l)])
    # Greedy reduction of the trace of the remaining contrast covariance.
    chosen = []
    for _ in range(max(BUDGETS)):
        gain = np.einsum("ij,ij->i", cov, cov) / (RIDGE + np.diag(cov))
        gain[chosen] = -np.inf
        j = int(np.argmax(gain))
        chosen.append(j)
        col = cov[:, j].copy()
        cov -= np.outer(col, col) / (RIDGE + cov[j, j])
    return {"random": order[:max(BUDGETS)], "coverage": order[chosen]}


def adjust(gram, prior, query, left, right, observed):
    # Each training label is a within-protocol difference between two variants.
    # Reversing a pair negates its kernel row and target, leaving scores unchanged.
    cross = gram[:, left] - gram[:, right]
    system = cross[left] - cross[right] + RIDGE * np.eye(len(left))
    residual = observed[:, None] - (prior[left] - prior[right])
    return prior[query] + cross[query] @ np.linalg.solve(system, residual)


def outcomes(y, predictions, panels):
    """Expected first-choice loss and hit with the benchmark tie convention."""
    if not np.isfinite(predictions).all():
        raise ValueError("Nonfinite forecast or missing held-out assignments")
    left = panels.left.to_numpy()
    sizes = panels["size"].to_numpy()
    best = np.maximum.reduceat(y, left)
    top = np.maximum.reduceat(predictions, left, axis=0)
    selected = np.isclose(predictions, np.repeat(top, sizes, axis=0), rtol=0, atol=TOL)
    truth = np.isclose(y, np.repeat(best, sizes), rtol=0, atol=TOL)
    count = np.add.reduceat(selected.astype(float), left, axis=0)
    regret = best[:, None] - np.add.reduceat(selected * y[:, None], left, axis=0) / count
    hit = np.add.reduceat((selected & truth[:, None]).astype(float), left, axis=0) / count
    return regret, hit


def verify_cold(panels, y, prior, archived):
    loss, hit = outcomes(y, prior, panels)
    for i, name in enumerate(("random_site_zero_delta", *PRIORS[1:])):
        rows = archived.loc[archived.model.eq(name)].set_index("parent_id", verify_integrity=True)
        expected = rows.loc[panels.parent_id, ["regret", "hit"]].to_numpy()
        if not np.allclose(np.c_[loss[:, i], hit[:, i]], expected, atol=1e-7, rtol=0):
            raise ValueError(f"Parent-wise scoring differs from the published zero-shot comparison for {name}")


def run_source(index, source, data, archived, out):
    frame = data.loc[data.source.eq(source)].reset_index(drop=True)
    panels = groups(frame, SOURCES[source])
    prior = frame[list(PRIORS)].to_numpy(dtype=float)
    y = frame.variant_y.to_numpy(dtype=float)
    verify_cold(panels, y, prior, archived)
    print(f"{source}: {len(panels)} parents on {panels.backbone_id.nunique()} backbones", flush=True)
    gram = design_matrix(frame[["parent_smiles", "variant_smiles", "parent_n_idx", "pair_id"]])
    if not np.isfinite(gram).all() or not np.allclose(gram, gram.T):
        raise ValueError("Invalid structural kernel")
    layouts = [("frozen", 0)] + [(p, b) for p in POLICIES for b in BUDGETS]
    keys = [(p, b, name) for p, b in layouts for name in PRIORS]
    sizes = panels["size"].to_numpy()
    site_panel = np.repeat(np.arange(len(panels)), sizes)
    # Each parent counts once per repetition. Also average parents within each backbone.
    w = 1 / panels.groupby("backbone_id").parent_id.transform("size").to_numpy()
    w /= w.sum()
    selection, results, fold_map = [], [], panels[["group_id", "parent_id", "backbone_id"]].copy()
    with gzip.open(out / f"{source}_site_scores.csv.gz", "wt", encoding="utf-8", newline="",
                   compresslevel=3) as writer:
        for rep in range(REPEATS):
            rng = np.random.default_rng([SEED, index, rep])
            block, pools = backbone_split(panels, rng)
            fold_map[f"repeat_{rep}"] = block
            values = {k: np.full_like(prior, np.nan) for k in layouts}
            values["frozen", 0] = prior
            seen = np.zeros(len(frame), dtype=int)
            for fold in range(FOLDS):
                query = np.flatnonzero(block[site_panel] == fold)
                seen[query] += 1
                plans = choose_panels(panels, pools, block, fold, gram, rng)
                for policy, order in plans.items():
                    chosen = panels.iloc[order]
                    idx = chosen.left.to_numpy()
                    if (not len(query) or chosen.backbone_id.nunique() != max(BUDGETS)
                            or np.any(block[order] == fold) or not chosen["size"].eq(2).all()):
                        raise ValueError("Overlapping query or an unequal measurement budget")
                    for rank, row in enumerate(chosen.itertuples(), 1):
                        selection.append(dict(repeat=rep, fold=fold, policy=policy, draw=rank,
                                              group_id=row.group_id, backbone_id=row.backbone_id,
                                              pair_a=frame.pair_id.iat[row.left], pair_b=frame.pair_id.iat[row.left + 1]))
                    for budget in BUDGETS:
                        l, r = idx[:budget], idx[:budget] + 1
                        pred = adjust(gram, prior, query, l, r, y[l] - y[r])
                        if rep == 0 and fold == 0:
                            reverse = adjust(gram, prior, query, r, l, y[r] - y[l])
                            if not np.allclose(reverse, pred, atol=1e-10, rtol=0):
                                raise ValueError("Site order changed held-out predictions")
                        values[policy, budget][query] = pred
            if not np.all(seen == 1):
                raise ValueError("Every site must be held out exactly once per repetition")
            scores = np.column_stack([values[k] for k in layouts])
            loss, hit = outcomes(y, scores, panels)
            raw = pd.DataFrame(scores, columns=[f"{p}_{b}_{m}" for p, b, m in keys])
            raw.insert(0, "pair_id", frame.pair_id)
            raw.insert(0, "fold", block[site_panel])
            raw.insert(0, "repeat", rep)
            raw.to_csv(writer, header=rep == 0, index=False, lineterminator="\n")
            for j, (policy, budget, model) in enumerate(keys):
                results.append(dict(source=source, repeat=rep, policy=policy, panels=budget,
                                    measurements=2*budget, prior=model, query_parents=len(panels),
                                    query_backbones=panels.backbone_id.nunique(),
                                    regret=loss[:, j].mean(), hit=hit[:, j].mean(),
                                    regret_backbone_equal=w @ loss[:, j], hit_backbone_equal=w @ hit[:, j]))
            if (rep + 1) % 5 == 0:
                print(f"{source} repeated backbone partitions: {rep+1}/{REPEATS}", flush=True)
    pd.DataFrame(selection).to_csv(out / f"{source}_calibration_order.csv", index=False)
    fold_map.to_csv(out / f"{source}_query_folds.csv", index=False)
    return pd.DataFrame(results)


def report(metrics, out):
    metrics.to_csv(out / "by_repeat.csv", index=False)
    overview, effects = [], []
    for source, table in metrics.groupby("source", sort=False):
        by = {(p, b, m): g.set_index("repeat", verify_integrity=True).sort_index()
              for (p, b, m), g in table.groupby(["policy", "panels", "prior"])}
        for (p, b, m), data in by.items():
            if list(data.index) != list(range(REPEATS)):
                raise ValueError("Incomplete matched repeats")
            cold = by["frozen", 0, m]
            other = by["random", b, m] if b else cold
            overview.append(dict(source=source, panels=b, assays=2*b, policy=p, prior=m,
                                 parents=int(data.query_parents.iat[0]), backbones=int(data.query_backbones.iat[0]),
                                 regret=data.regret.mean(), hit=data.hit.mean(),
                                 backbone_regret=data.regret_backbone_equal.mean(),
                                 d_regret_vs_frozen=(data.regret - cold.regret).mean() if b else None,
                                 d_regret_vs_random=(data.regret - other.regret).mean() if p == "coverage" else None))
        for budget in BUDGETS:
            focus = by["coverage", budget, "chem_site"]
            for name, control in [
                ("random_chem_site", by["random", budget, "chem_site"]),
                ("frozen_chem_site", by["frozen", 0, "chem_site"]),
                ("frozen_CycDelta", by["frozen", 0, PRIORS[3]]),
                ("coverage_no_prior", by["coverage", budget, "no_prior"]),
                ("coverage_explicit_edit", by["coverage", budget, "explicit_edit"]),
                ("coverage_CycDelta", by["coverage", budget, PRIORS[3]]),
            ]:
                diff = focus.regret - control.regret
                effects.append(dict(source=source, panels=budget, assays=2*budget, comparator=name,
                                    parents=int(focus.query_parents.iat[0]), backbones=int(focus.query_backbones.iat[0]),
                                    primary=bool(budget == PRIMARY and name == "random_chem_site"),
                                    coverage_chem_regret=focus.regret.mean(), control_regret=control.regret.mean(),
                                    coverage_chem_hit=focus.hit.mean(), control_hit=control.hit.mean(),
                                    d_regret=diff.mean(), d_hit=(focus.hit - control.hit).mean(),
                                    d_backbone_regret=(focus.regret_backbone_equal-control.regret_backbone_equal).mean(),
                                    lower_repeats=int((diff < -TOL).sum()), repeats=REPEATS,
                                    split_p10=diff.quantile(.1), split_p90=diff.quantile(.9)))
    pd.DataFrame(overview).sort_values(["source", "panels", "prior", "policy"]).to_csv(
        out / "design_overview.csv", index=False)
    result = pd.DataFrame(effects)
    result.to_csv(out / "paired_effects.csv", index=False)
    for row in result.loc[result.primary].itertuples():
        print(f"{row.source} 16 panels | coverage minus random regret={row.d_regret:+.6f} "
              f"hit={row.d_hit:+.6f} | lower loss in {row.lower_repeats}/{REPEATS} partitions")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    if args.threads < 1:
        parser.error("--threads must be positive")
    with threadpool_limits(limits=args.threads):
        data, archived = frozen_inputs()
        metrics = [run_source(i, s, data, archived, args.out) for i, s in enumerate(SOURCES)]
        report(pd.concat(metrics, ignore_index=True), args.out)
    meta = dict(sources=SOURCES, budgets=BUDGETS, folds=FOLDS, repeats=REPEATS, seed=SEED,
                ridge=RIDGE, priors=PRIORS, policies=POLICIES, inputs_git_blob=ARCHIVE,
                versions=dict(rdkit=rdBase.rdkitVersion, numpy=np.__version__, pandas=pd.__version__),
                primary="16 binary panels, chem_site residual correction, coverage minus random regret by source",
                interpretation="Retrospective within-series calibration. Split quantiles are descriptive only.",
                script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    (args.out / "summary.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    print(f"B_SUPPORT_DESIGN_OK sources={len(SOURCES)} parents={sum(SOURCES.values())} "
          f"folds={FOLDS} repeats={REPEATS} primary_panels={PRIMARY}")


if __name__ == "__main__":
    main()
