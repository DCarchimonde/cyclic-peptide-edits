"""B_17. Select 16 measured Kelly panels for one batch of three published Ly parents."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from threadpoolctl import threadpool_limits

import external_ly as ly
import query_design as query
import support_challenge as challenge
import support_design as base


DONOR = "2021_Kelly"
ROOT = base.ROOT.parent
TRUTH = ROOT / "configs/ly2024_transfer_endpoints.csv"
STRUCTURE = ["pair_id", "parent_smiles", "variant_smiles", "parent_n_idx"]
PARENTS = ("14a", "18a", "19a")
METHODS = ("query_trace", "query_nearest", *challenge.STRATEGIES, "frozen_chem")
DONOR_BLOBS = {"model/predictions.csv": "6a0701c71441726b646705a66e113317c942df2b",
               "model/common_support.csv": "08e0943ed4c60f89133fdd50f2b5ad712803a552"}


def checked_csv(relative):
    path = base.ROOT / relative
    raw = path.read_bytes()
    lf = raw.replace(b"\r\n", b"\n")
    versions = (raw, lf, lf.replace(b"\n", b"\r\n"))
    if not any(hashlib.sha1(b"blob %d\0" % len(b) + b).hexdigest() == DONOR_BLOBS[relative] for b in versions):
        raise ValueError(f"Restore the frozen B_04 file from the public ZIP: {relative}")
    return pd.read_csv(path)


def donor_panel():
    data, _ = base.frozen_inputs()
    frame = data.loc[data.source.eq(DONOR)].reset_index(drop=True)
    groups = base.groups(frame, base.SOURCES[DONOR])
    common = checked_csv("model/common_support.csv").set_index("pair_id", verify_integrity=True)
    roles = common.loc[frame.pair_id]
    if (not roles.split.eq("test").all() or not frame.split.eq("test").all()
            or not np.array_equal(roles.group_id, frame.group_id)):
        raise ValueError("Kelly donor observations must all be held out of B_04 fitting and epoch selection")
    forecasts = checked_csv("model/predictions.csv")
    frozen = forecasts.loc[forecasts.model.eq("chem_site")].set_index("pair_id", verify_integrity=True)
    prior = frozen.loc[frame.pair_id, "pred_delta"].to_numpy(float)
    if not np.isfinite(prior).all():
        raise ValueError("Incomplete Kelly priors")
    return frame, groups, prior


def target_panel(out, threads):
    structures, sha, _ = ly.read_source()
    # Reapply B_08 eligibility to every c/d/e structure; only two sites qualify per parent.
    edges, audit = [], []
    for name in PARENTS:
        parent = structures[name]
        for option in ly.PANELS[name]:
            child = structures[option]
            if ly.eligible(Chem.MolFromSmiles(parent)) or ly.eligible(Chem.MolFromSmiles(child)):
                raise ValueError(f"Invalid B_08 graph: {name} or {option}")
            site = ly.edits_for(child)[0].get(parent)
            expected = option[-1] in "cd"
            if (site is not None) != expected:
                raise ValueError(f"Unexpected edit assignment for {name}/{option}")
            audit.append(dict(parent=name, candidate=option, eligible=expected))
            if expected:
                edges.append(dict(group_id=name, pair_id=option, parent_smiles=parent, variant_smiles=child,
                                  parent_n_idx=site[0], variant_n_idx=site[1]))
    pd.DataFrame(audit).to_csv(out / "candidate_audit.csv", index=False)
    linked, seen = ly.audit_overlap(structures, set(structures.values()), out)
    if linked or seen:
        raise ValueError(f"Externality check failed: linked={linked}, snapshot_matches={seen}")
    scored, checkpoint = ly.score_panels(edges, out, threads)
    if scored != list(PARENTS):
        raise ValueError("B_08 frozen heads cannot score the full external target")
    panel = pd.DataFrame(edges)
    fresh = pd.read_csv(out / "predictions.csv").query("model == 'chem_site'")
    keys = ["parent", "candidate"]
    prior = fresh.set_index(keys, verify_integrity=True).predicted_delta
    order = pd.MultiIndex.from_frame(panel[["group_id", "pair_id"]].set_axis(keys, axis=1))
    scores = prior.loc[order].to_numpy(float)
    if not np.isfinite(scores).all():
        raise ValueError("Nonfinite Ly prior")
    archive = None
    for marker in sorted((ROOT / "runs").glob("external_*/summary.json"), reverse=True):
        old = json.loads(marker.read_text(encoding="utf-8"))
        if old.get("source_sha256") != sha or old.get("checkpoint_sha256") != checkpoint:
            continue
        old_scores = pd.read_csv(marker.parent / "predictions.csv").query("model == 'chem_site'")
        reference = old_scores.set_index(keys, verify_integrity=True).loc[order, "predicted_delta"].to_numpy(float)
        if not np.allclose(scores, reference, rtol=0, atol=1e-5):
            raise ValueError("B_08 chem_site scores disagree with this six-option replay")
        archive = marker.parent.name
        break
    return panel, scores, dict(source_sha256=sha, baseline_checkpoint=checkpoint["chem_site"],
                               b08_replayed=archive, linked_sources=linked, snapshot_matches=seen)


def forecast(donor, groups, prior, target, target_prior, out):
    # No Ly endpoint or published target order enters the acquisition or the residual fit.
    gram = base.design_matrix(pd.concat([donor[STRUCTURE], target[STRUCTURE]], ignore_index=True))
    similarity = challenge.parent_similarity(donor, groups)
    binary = groups.loc[groups["size"].eq(2)]
    pools = [part.index.to_numpy() for _, part in binary.groupby("backbone_id")]
    if len(pools) < challenge.BUDGET:
        raise ValueError("Too few independent donor backbones for the preset budget")
    starts = groups.left.to_numpy()
    protocols = groups.protocol_id.to_numpy()
    truth = donor.variant_y.to_numpy(float)
    all_prior = np.concatenate([prior, target_prior])[:, None]
    q = np.arange(len(target)) + len(donor)
    u, v = q[::2], q[1::2]
    weights = np.full(len(u), 1 / len(u))
    qvar = gram[u, u] + gram[v, v] - 2 * gram[u, v]
    records, choices = [], []
    for rep in range(base.REPEATS):
        rng = np.random.default_rng([20261212, 17, rep])
        order = rng.permutation([rng.choice(pool) for pool in pools])
        left = starts[order]
        right = left + 1
        cov = query.contrast_kernel(gram, left, right, left, right)
        cross = query.contrast_kernel(gram, u, v, left, right)
        plans = challenge.select(order, starts, protocols, similarity, gram, rng)
        position = {g: j for j, g in enumerate(order)}
        fallback = [position[g] for g in plans["contrast_d_opt"]]
        extra, ties = query.query_plans(cov, cross, qvar, weights, fallback)
        plans.update({name: order[ix] for name, ix in extra.items()})
        for method in METHODS:
            prediction = target_prior
            if method != "frozen_chem":
                selected = plans[method]
                if len(set(selected)) != challenge.BUDGET or not set(selected) <= set(order):
                    raise ValueError("Incorrect distinct-panel budget")
                l = starts[selected]
                r = l + 1
                prediction = base.adjust(gram, all_prior, q, l, r, truth[l]-truth[r])[:, 0]
                choices.append(dict(repeat=rep, method=method, pool=len(order), fallback=ties.get(method, 0),
                                    selected_groups="|".join(groups.group_id.to_numpy()[selected])))
            for row, estimate in zip(target.itertuples(), prediction, strict=True):
                records.append(dict(repeat=rep, method=method, parent=row.group_id, candidate=row.pair_id,
                                    prediction=float(estimate)))
    scores = pd.DataFrame(records)
    scores.to_csv(out / "transfer_predictions.csv", index=False)
    pd.DataFrame(choices).to_csv(out / "selected_panels.csv", index=False)
    return scores


def assess(scores, out):
    measurements = pd.read_csv(TRUTH)
    keys = ["parent", "candidate"]
    if set(map(tuple, measurements[keys].to_numpy())) != set(map(tuple, scores[keys].to_numpy())) or len(measurements) != 6:
        raise ValueError("The scored and measured option sets do not match")
    truth = measurements.assign(log_pe=-measurements.minus_log10_pe)
    joined = scores.merge(truth, on=keys, validate="many_to_one")
    rows = []
    for (rep, method, parent), part in joined.groupby(["repeat", "method", "parent"]):
        if len(part) != 2 or not np.isfinite(part[["prediction", "log_pe"]].to_numpy()).all():
            raise ValueError("Each tested parent requires two finite candidate forecasts and endpoints")
        keep = np.isclose(part.prediction, part.prediction.max(), rtol=0, atol=base.TOL)
        best = part.log_pe.max()
        spread = part.reported_spread
        rows.append(dict(repeat=rep, method=method, parent=parent, measured_best=part.loc[part.log_pe.idxmax(), "candidate"],
                         measured_gap=float(best-part.log_pe.min()),
                         published_ranges_overlap=bool((part.log_pe-spread).max() <= (part.log_pe+spread).min()),
                         selected="|".join(part.loc[keep, "candidate"]), tied=int(keep.sum()) > 1,
                         regret=float(best-part.loc[keep, "log_pe"].mean()),
                         hit=float(np.isclose(part.loc[keep, "log_pe"], best, rtol=0, atol=base.TOL).mean())))
    details = pd.DataFrame(rows)
    details.to_csv(out / "choices_by_repeat.csv", index=False)
    by_parent = details.groupby(["method", "parent"], as_index=False).agg(
        measured_best=("measured_best","first"), gap=("measured_gap","first"),
        published_ranges_overlap=("published_ranges_overlap","first"), regret=("regret","mean"),
        hit=("hit","mean"), tie_draws=("tied","sum"), repeats=("repeat","size"))
    if len(by_parent) != len(METHODS)*3 or not by_parent.repeats.eq(base.REPEATS).all():
        raise ValueError("Expected 20 calibration draws for each method and target parent")
    by_parent.to_csv(out / "external_parents.csv", index=False)
    summary = by_parent.groupby("method")[["regret", "hit"]].mean()
    summary["query_minus_method_regret"] = summary.at["query_trace", "regret"] - summary.regret
    summary["query_minus_method_hit"] = summary.at["query_trace", "hit"] - summary.hit
    summary["primary_comparator"] = summary.index.isin(["frozen_chem", "contrast_d_opt"])
    summary.to_csv(out / "external_transfer.csv")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=2)
    a = parser.parse_args()
    a.out.mkdir(exist_ok=True, parents=True)
    with threadpool_limits(limits=a.threads):
        donor, groups, prior = donor_panel()
        target, target_prior, meta = target_panel(a.out, a.threads)
        scores = forecast(donor, groups, prior, target, target_prior, a.out)
    assess(scores, a.out)
    meta.update(donor=DONOR, target_doi=ly.DOI, target_parents=len(PARENTS), panels=challenge.BUDGET,
                repeats=base.REPEATS, ridge=base.RIDGE, labels_sha256=hashlib.sha256(TRUTH.read_bytes()).hexdigest(),
                previously_reviewed_external_source=True)
    (a.out / "summary.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    print(f"B_EXTERNAL_TRANSFER_OK parents={len(PARENTS)} donor_panels={challenge.BUDGET} "
          f"repeats={base.REPEATS} linked=0 b08_replay={'6/6' if meta['b08_replayed'] else 'unavailable'}")


if __name__ == "__main__":
    main()
