"""B106. Compare frozen outer-series models on identical B103 exchange references."""
import argparse
from pathlib import Path
import hashlib
import json

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import cluster_review as audit
import coverage_challenge as split
import decision_compare as review
import heldout_design as study
import ring_context as ring
import ring_context_controls as controls
import source_swap
import support_design as base
import value_factorial as value

NCAA = "references_series/ncaa/matched_outer_predictions.csv"
BLOB = "fb5ab7116efe7d743dd8c4aec0128e6e4dcb1630"
REFERENCE = ("CycDelta_matched_refit", "ncAA_RepDistill_matched_readout")
ZERO = "random_site_zero_delta"
MEDIAN = "train_median_delta"
PRIORS = (ZERO, MEDIAN, "chem_only", "chem_site", "explicit_edit", "extratrees_abs_diff",
          "plain_fusion", "v01_predict_pair", *REFERENCE)
KERNELS = ("original", "undirected")
SIGN = "zero_prior_sign"
CANDIDATE = ("undirected", SIGN)
ARMS = [(k, p) for k in KERNELS for p in (*PRIORS, SIGN)]
B103 = base.ROOT / "reference_context"


def lf(p):
    return hashlib.sha256(p.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def load_scores():
    data, archive = base.frozen_inputs()
    raw = (base.ROOT/NCAA).read_bytes().replace(b"\r\n", b"\n")
    if BLOB not in {hashlib.sha1(b"blob %d\0" % len(x) + x).hexdigest()
                    for x in (raw, raw.replace(b"\n", b"\r\n"))}:
        raise ValueError("Unexpected ncAA outer predictions")
    def table(name):
        return pd.read_csv(base.ROOT/name).pivot(index="pair_id", columns="model", values="pred_delta")
    pred = table("model/series_sensitivity/out_of_series_predictions.csv")
    for name, model in zip(("references_series/cycdelta/matched_outer_predictions.csv", NCAA),
                           REFERENCE, strict=True):
        t = table(name).reindex(pred.index)
        shared = [c for c in t if c != model]
        if not np.allclose(t[shared], pred[shared], rtol=0, atol=1.e-10):
            raise ValueError("Outer score files disagree on shared models")
        pred[model] = t[model]
    if (pred.shape != (4272, 10) or set(pred) != set(PRIORS) or not np.isfinite(pred).all().all()
            or pred[ZERO].ne(0).any() or archive.split.ne("leave_one_series_out").any()):
        raise ValueError("Different outer-series benchmark")
    return data, archive, pred


def cold_replay(data, archive, pred):
    """Include the nine small-series parents in this numerical replay only."""
    rows = []
    for name, frame in data.groupby("source", sort=True):
        frame = frame.reset_index(drop=True)
        menus = base.groups(frame, frame.parent_id.nunique())
        p = pred.loc[frame.pair_id, list(PRIORS)].to_numpy(float)
        if np.ptp(p[:, 1]) > audit.TOL:
            raise ValueError("Training median differs within series")
        loss, hit = base.outcomes(frame.variant_y.to_numpy(float), p, menus)
        for i, model in enumerate(PRIORS):
            old = archive[archive.model == model].set_index("parent_id", verify_integrity=True)
            old = old.loc[menus.parent_id]
            if not np.array_equal(old.series_id.to_numpy(), menus.series_id.to_numpy()):
                raise ValueError("Parent and series identifiers disagree")
            err = np.abs(old[["regret", "hit"]].to_numpy() - np.column_stack((loss[:, i], hit[:, i])))
            rows.append(dict(source=name, prior=model, parents=len(menus), checks=err.size,
                             max_error=err.max(), passed=int((err <= audit.TOL).sum())))
    if sum(r["passed"] for r in rows) != 22060 or len(archive) != 11030:
        raise ValueError("Original 1,103-parent cold metrics changed")
    return rows


def stats(y, p, menus):
    loss, hit = base.outcomes(y, p, menus)
    return np.stack([loss, hit, loss >= audit.LARGE], axis=-1)


def lock(i, name, f, menus, expected):
    x = f[source_swap.STRUCTURE]
    bank, _ = ring.views(x)
    kernels, _, _ = controls.designs(x, menus, i, bank)
    layouts = value.freeze(i, name, menus, study.identities(f, menus), kernels["original"])
    digest = value.digest(layouts)
    if digest != expected:
        raise ValueError("Different acquisition, pool or split")
    return {k: kernels[k] for k in KERNELS}, layouts, digest


def evaluate(menus, y, p, kernels, layouts):
    cold = stats(y, p, menus)
    values = np.full((20, len(menus), len(ARMS), 8, 3), np.nan)
    sizes = menus["size"].to_numpy()
    for tag, test, choices in layouts:
        q = np.flatnonzero(np.repeat(test, sizes))
        view = menus.loc[test].reset_index(drop=True).copy()
        view["left"] = np.cumsum(sizes[test]) - sizes[test]
        paid = menus.left.to_numpy()[choices["d_opt_exchange"]]
        rep = tag["rep"] - 1
        if np.intersect1d(q, np.r_[paid, paid+1]).size or not np.isnan(values[rep, test]).all():
            raise ValueError("Repeated or purchased query")
        batch = []
        for k in KERNELS:
            g = kernels[k]
            costs = []
            for n in range(1, 9):
                a = paid[:n]
                d = y[a] - y[a+1]
                revised = base.adjust(g, p, q, a, a+1, d)
                signed = base.adjust(g, p[:, :1], q, a, a+1, np.sign(d))
                costs.append(np.column_stack([revised, signed]))
            batch.append(np.stack(costs, axis=-1))
        forecasts = np.concatenate(batch, axis=1).reshape(len(q), -1)
        values[rep, test] = stats(y[q], forecasts, view).reshape(len(view), len(ARMS), 8, 3)
    if not np.isfinite(values).all():
        raise ValueError("Incomplete outcomes")
    warm = values.mean(axis=0)
    for k in KERNELS:
        if not np.allclose(warm[:, ARMS.index((k, ZERO))], warm[:, ARMS.index((k, MEDIAN))],
                           atol=1.e-10, rtol=0):
            raise ArithmeticError("A constant prior changed rankings")
    return cold, warm


def compare(i, name, menus, cold, warm, curves, scores, bands, replay):
    weights = {key: review.weights(menus[key], i, j) for j, key in enumerate(review.CLUSTERS)}
    summary = warm.mean(axis=2)
    scores.extend(dict(target=name, parents=len(menus), kernel="cold", prior=model,
                       budget=0, integrated=False, **dict(zip(review.ENDPOINTS, x, strict=True)))
                  for model, x in zip(PRIORS, cold.mean(axis=0), strict=True))

    def contrast(kind, arm, ctrl, delta, primary=False):
        row = dict(target=name, parents=len(menus), contrast=kind, kernel=arm[0], prior=arm[1],
                   control_kernel=ctrl[0], control=ctrl[1], primary=primary)
        for j, key in enumerate(review.ENDPOINTS):
            row["delta_"+key] = delta[:, j].mean()
        d = delta[:, 0]
        for key, (codes, counts, w) in weights.items():
            totals = np.bincount(codes, weights=d)
            prefix = key.split("_")[0]
            row[prefix+"_lo"], row[prefix+"_hi"] = np.quantile((w @ totals)/(w @ counts), [.025,.975])
            row[prefix+"_equal"] = (totals/counts).mean()
        row["support"] = bool(row["delta_regret"] < -audit.TOL and
                              max(row["protocol_hi"], row["protocol_equal"], row["backbone_equal"]) < 0)
        bands.append(row)

    for a, (k, p) in enumerate(ARMS):
        old_key = k + "_exchange_" + ("sign" if p == SIGN else "raw")
        for b, cost in enumerate((*review.GRID, None)):
            x = summary[:, a] if cost is None else warm[:, a, b]
            row = dict(target=name, parents=len(menus), kernel=k, prior=p,
                       budget=cost, integrated=cost is None)
            row.update(zip(review.ENDPOINTS, x.mean(axis=0), strict=True))
            scores.append(row)
            if p in (ZERO, SIGN) and cost is not None:
                old = curves.loc[(name, old_key, cost)]
                for endpoint in review.ENDPOINTS:
                    expected = float(old[endpoint])
                    replay.append(dict(target=name, policy=old_key, budget=cost, endpoint=endpoint,
                                       value=row[endpoint], expected=expected,
                                       match=bool(abs(row[endpoint]-expected) <= audit.TOL)))
        source = ZERO if p == SIGN else p
        contrast("warm_minus_cold", (k,p), ("cold",source),
                 summary[:, a] - cold[:, PRIORS.index(source)])
        if (k,p) != CANDIDATE:
            contrast("candidate_minus_warm", CANDIDATE, (k,p),
                     summary[:, ARMS.index(CANDIDATE)]-summary[:, a], k == "undirected" and p in REFERENCE)
        if k == "undirected":
            contrast("undirected_minus_original", (k,p), ("original",p),
                     summary[:, a] - summary[:, ARMS.index(("original",p))])
    for j, p in enumerate(PRIORS):
        contrast("candidate_minus_cold", CANDIDATE, ("cold",p), summary[:, ARMS.index(CANDIDATE)]-cold[:,j])


def kernel_summary(i, name, menus, warm):
    """Post-readout comparison for a uniform draw from eight nonconstant models."""
    priors = PRIORS[2:]
    avg = {k: warm[:, [ARMS.index((k, p)) for p in priors]].mean(axis=(1, 2)) for k in KERNELS}
    d = avg["undirected"] - avg["original"]
    rows = []
    for j, key in enumerate(review.CLUSTERS):
        codes, counts, w = review.weights(menus[key], i, j)
        totals = np.zeros((len(counts), d.shape[1]))
        np.add.at(totals, codes, d)
        draws = (w @ totals)/(w @ counts)[:, None]
        lower, upper = np.quantile(draws, [.025, .975], axis=0)
        equal = (totals/counts[:, None]).mean(axis=0)
        for m, endpoint in enumerate(review.ENDPOINTS):
            rows.append(dict(target=name, post_readout=True, parents=len(menus), priors=len(priors),
                             cluster=key, groups=len(counts), endpoint=endpoint,
                             original=avg["original"][:,m].mean(), undirected=avg["undirected"][:,m].mean(),
                             delta=d[:,m].mean(), lower=lower[m], upper=upper[m], equal=equal[m]))
    return rows


def main(out, threads=1):
    out.mkdir(exist_ok=True, parents=True)
    if (threads < 1 or any(out.iterdir()) or base.RIDGE != .25 or study.NBUY != 8 or
            audit.DRAWS != 5000 or audit.TOL != 1.e-7 or review.GRID != tuple(range(2,17,2))):
        raise ValueError("Use fresh output and original benchmark")
    checks = json.loads((B103/"status.json").read_bytes())["sha256_lf"]
    for f in ("curves.csv", "schedules.json"):
        if lf(B103/f) != checks[f]:
            raise ValueError("B103 reference changed")
    split.write(out/"plan.json", dict(orders="d_opt_exchange", candidate=CANDIDATE,
        primary_controls=[("undirected", m) for m in REFERENCE],
        rule="Integrated regret delta below -1e-7, negative upper 95% protocol limit and negative equal "
             "protocol and backbone effects across all four comparisons.",
        priors=PRIORS, kernels=KERNELS, budgets=review.GRID,
        post_readout="Average paired effects across PRIORS[2:] within each parent before cluster reweighting.", draws=audit.DRAWS, seed=review.SEED,
        blobs={**base.ARCHIVE,NCAA:BLOB}, code_lf=lf(Path(__file__)),
        b103={k:checks[k] for k in ("curves.csv","schedules.json")}))
    expected = json.loads((B103/"schedules.json").read_bytes())
    curves = pd.read_csv(B103/"curves.csv").query("removed==0").set_index(
        ["target","policy","cost"], verify_integrity=True)
    data, archive, pred = load_scores()
    scores, bands, replay, pending, locks = [], [], [], {}, {}
    pooled = []
    with threadpool_limits(limits=threads):
        for i,(name,n) in enumerate(base.SOURCES.items()):
            f = data[data.source.eq(name)].reset_index(drop=True)
            menus = base.groups(f,n)
            bank, layouts, locks[name] = lock(i, name, f, menus, expected[name]["0"])
            pending[name] = i, f, menus, bank, layouts
            print(f"B106 locked {name}", flush=True)
        split.write(out/"schedules.json", locks)
        cold_checks = cold_replay(data, archive, pred)
        for name, (i, frame, menus, bank, layouts) in pending.items():
            p = pred.loc[frame.pair_id, list(PRIORS)].to_numpy(float)
            y = frame.variant_y.to_numpy(float)
            cold, warm = evaluate(menus, y, p, bank, layouts)
            compare(i, name, menus, cold, warm, curves, scores, bands, replay)
            pooled.extend(kernel_summary(i, name, menus, warm))
    for r in pooled:
        selected = [b["delta_"+r["endpoint"]] for b in bands if b["target"] == r["target"] and
                    b["contrast"] == "undirected_minus_original" and b["prior"] in PRIORS[2:]]
        if len(selected) != 8 or abs(np.mean(selected) - r["delta"]) > 1.e-10:
            raise ArithmeticError("Inconsistent model averaging")
    primary = [r for r in bands if r["primary"]]
    if (len(pooled) != 12 or len(primary) != 4 or len(replay) != 192 or not all(r["match"] for r in replay)
            or len(scores) != 2*(10+22*9) or len(bands) != 2*(22+21+11+10)):
        raise ValueError(f"Incomplete comparisons {len(primary)}, {len(scores)}, {len(bands)}, {sum(r['match'] for r in replay)}/192 replays")
    for tag, rows in (("cold_replay",cold_checks), ("replay",replay), ("means",scores),
                      ("contrasts",bands), ("kernel_summary",pooled)):
        pd.DataFrame(rows).to_csv(out/(tag+".csv"), index=False, lineterminator="\n")
    passed = sum(r["support"] for r in primary)
    split.write(out/"status.json", dict(status="OK", passed=passed, internal_support=passed == 4,
        cold_values=sum(r["passed"] for r in cold_checks), b103_values=len(replay), folds=200,
        parents=sum(base.SOURCES.values()), sha256_lf={f.name:lf(f) for f in sorted(out.iterdir())}))
    print(f"B_PRIOR_BENCHMARK_OK cold=22060/22060 B103=192/192 primary={passed}/4", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=1)
    opts = parser.parse_args()
    main(opts.out, opts.threads)
