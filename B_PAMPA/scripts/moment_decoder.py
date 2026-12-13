"""B101. Predict site choice using B87 signed moments at fixed B55 purchases."""
import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
import sklearn
from rdkit import rdBase
from threadpoolctl import threadpool_limits

import choice_orders
import cluster_review as audit
import coverage_challenge as split
import decision_compare as review
import exchange_orders
import heldout_design as study
import path_readout
import policy_features
import query_design
import source_swap
import support_design as base
import transport_moments as fit
import transport_search

SCHEDULES = ("d_opt_binary", "d_opt_exchange")
DECODERS = ("moment_sign", "krr", "sign_krr", "geometry_sign",
            "shuffled_sign", "independent_sign", "moment_raw")
COSTS = (*review.GRID, None)
PRIMARY, CONTROL = DECODERS[:2]
PAIRS = [(PRIMARY, other) for other in DECODERS[1:]] + [("moment_raw", "krr")]


def lf_sha(path):
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def inputs(folder, orders, temp, threads):
    if orders is None:
        choice_orders.main(temp, threads)
        orders = temp / choice_orders.FROZEN
    elif orders.is_dir():
        orders = orders / choice_orders.FROZEN
    stream = orders.read_bytes().replace(b"\r\n", b"\n")
    if exchange_orders.OLD_SHA not in [hashlib.sha256(x).hexdigest()
                                       for x in (stream, stream.replace(b"\n", b"\r\n"))]:
        raise ValueError("Different B55 schedule")
    if folder is None:
        folder = temp
        transport_search.main(folder, threads)
        fit.main(folder, threads)
    meta = json.loads((folder / fit.REPORTS[1]).read_bytes())
    report = folder / fit.REPORTS[0]
    if (meta["status"] != "OK" or meta["core_inputs"] != base.ARCHIVE or
            meta["models"] != fit.PARAM or tuple(meta["views"]) != fit.VIEWS or
            meta["null_seed"] != fit.SEED or meta["directions"] != 2 or
            meta["examples"] != 648228 or split.sha(report) != meta["report_sha256"]):
        raise ValueError("Different B87 model or incomplete training")
    orders = json.loads(stream)
    if set(orders) != set(base.SOURCES):
        raise ValueError("Different B55 studies")
    frames = policy_features.load_inputs()
    verified, banks = {}, {}
    counts = pd.read_csv(report).set_index("target", verify_integrity=True)
    for index, (name, (frame, menus, ids)) in enumerate(frames.items()):
        f = fit.path(folder, name)
        donor, = set(frames) - {name}
        ix = fit.indexing(menus, ids)
        shape = (len(ix[0]), len(ix[3]))
        if (split.sha(f) != meta["hashes"][name] or counts.loc[name, "donor"] != donor
                or counts.loc[name, "target_pairs"] != np.prod(shape)
                or orders[name]["pair_ids"] != frame.pair_id.tolist()):
            raise ValueError("Different study, bank or pair order")
        with np.load(f, allow_pickle=False) as z:
            if (str(z["donor"].item()) != donor or str(z["target"].item()) != name or
                    not np.array_equal(z["pair_ids"], frame.pair_id.to_numpy(dtype=str))):
                raise ValueError("Cross-study direction or bank axes changed")
            bank = np.stack((z["real"], z["null"]), axis=-1)
        if bank.shape != (*shape, 2) or not np.isfinite(bank).all():
            raise ValueError("Incomplete transfer bank")
        layouts = study.layouts(index, name, menus, ids, [])
        blocks = []
        for (tag, test, pool), saved in zip(layouts, orders[name]["folds"], strict=True):
            if (tag["rep"] != saved["rep"] or tag["block"] != saved["block"] or
                    np.flatnonzero(test).tolist() != saved["test"]):
                raise ValueError("B55 query assignments changed")
            order = {k: np.asarray(saved["orders"][k], int) for k in SCHEDULES}
            bills = study._checked_orders(menus, test, pool, order, ids, tag)
            if len(bills) != 16:
                raise ValueError("Incorrect B55 paid units")
            blocks.append((tag["rep"] - 1, test, order))
        if len(blocks) != 100:
            raise ValueError("Missing folds")
        banks[name] = (index, frame, menus, ix, bank, blocks)
        verified[name] = dict(donor=donor, sha256=meta["hashes"][name], folds=len(blocks),
                              rows=shape[0], columns=shape[1],
                              content_sha256=hashlib.sha256(bank.astype("<f8").tobytes()).hexdigest())
    return banks, dict(models=verified, training_lf_sha256=lf_sha(report), sklearn_fit=meta["sklearn"])


def project(edge, u, v, sizes):
    """Least squares scores on disjoint complete menus with zero mean in each."""
    degree = np.repeat(sizes, sizes)
    scores = np.zeros((len(degree), edge.shape[1]))
    np.add.at(scores, u, edge)
    np.add.at(scores, v, -edge)
    return scores / degree[:, None]


def decode(H, H0, C, R, y):
    """Every call receives one prefix of paid differences only. All outputs are edges."""
    sd = np.sqrt(np.diag(R))
    corr = R / np.outer(sd, sd)
    np.fill_diagonal(corr, 1.)
    if np.max(abs(corr)) > 1 + 1.e-10:
        raise ValueError("Invalid observation covariance")
    A = (2 / np.pi) * np.arcsin(np.clip(corr, -1., 1.))
    s = np.sign(y)
    whitened = np.linalg.solve(A, s)
    raw, unit = np.linalg.solve(R, np.column_stack([y, s])).T
    return np.column_stack((
        2*H @ whitened, C @ raw, C @ unit,
        np.sqrt(2/np.pi)*(C/sd) @ whitened,
        2*H0 @ whitened, 2*H @ s, np.sqrt(2*np.pi)*(H*sd) @ raw))


def self_test():
    rng = np.random.default_rng(10101)
    sizes = np.array([2, 3, 4])
    i, j = np.triu_indices(sizes.sum(), 1)
    p = np.repeat(np.arange(len(sizes)), sizes)
    ok = p[i] == p[j]
    i, j = i[ok], j[ok]
    edge = rng.normal(size=(len(i), 6))
    scores = project(edge, i, j, sizes)
    B = np.eye(sizes.sum())[i] - np.eye(sizes.sum())[j]
    x = rng.normal(size=(8, 12))
    R = x @ x.T + base.RIDGE*np.eye(len(x))
    C = rng.normal(size=(len(i), 12)) @ x.T
    H, H0 = rng.normal(size=(2, *C.shape))
    y = rng.normal(size=8)
    y[1] = 0.
    flip = (-1.)**np.arange(8)
    raw = decode(H, H0, C, R, y)
    changed = decode(H*flip, H0*flip, C*flip, R*np.outer(flip, flip), y*flip)
    geometry = decode(C/np.sqrt(2*np.pi*np.diag(R)), H0, C, R, y)
    eq = lambda a, b: bool(np.allclose(a, b, atol=1e-10, rtol=0.))
    results = dict(least_squares=eq(scores, np.linalg.lstsq(B, edge, rcond=None)[0]),
                   query_reversal=eq(scores, project(-edge, j, i, sizes)),
                   paid_reversal=eq(raw, changed),
                   geometry_sign=eq(geometry[:, 0], geometry[:, 3]),
                   geometry_raw=eq(geometry[:, -1], geometry[:, 1]),
                   no_contrast=eq(decode(H, H0, C, R, np.zeros_like(y)), 0.))
    if not all(results.values()):
        raise ArithmeticError(str(results))
    return results


def evaluate(frame, menus, ix, bank, blocks):
    g = base.design_matrix(frame[source_swap.STRUCTURE])
    sizes = menus["size"].to_numpy()
    values = np.full((20, len(menus), len(SCHEDULES), len(DECODERS), 8, 3), np.nan)
    y = frame.variant_y.to_numpy(dtype=float)
    owner, u, v, ref, left = ix
    max_error = 0.
    starts = menus.left.to_numpy()
    for rep, test, orders in blocks:
        if not np.isnan(values[rep, test]).all():
            raise ValueError("Repeated query")
        q = np.flatnonzero(np.repeat(test, sizes))
        local = menus.loc[test].reset_index(drop=True).copy()
        local["left"] = np.cumsum(sizes[test]) - sizes[test]
        use = np.flatnonzero(test[owner])
        a, b = u[use], v[use]
        i, j = np.searchsorted(q, a), np.searchsorted(q, b)
        if (not np.array_equal(q[i], a) or not np.array_equal(q[j], b) or
                len(i) != np.sum(sizes[test]*(sizes[test]-1)//2)):
            raise ValueError("Incomplete pair menu")
        for h, name in enumerate(SCHEDULES):
            order = orders[name]
            col = np.searchsorted(ref, order)
            first = left[col]
            if not np.array_equal(first, starts[order]) or np.intersect1d(q, np.r_[first, first+1]).size:
                raise ValueError("Purchase crosses query")
            H, H0 = np.moveaxis(bank[np.ix_(use, col)], -1, 0)
            C = query_design.contrast_kernel(g, a, b, first, first+1)
            R = query_design.contrast_kernel(g, first, first+1, first, first+1) + base.RIDGE*np.eye(8)
            batch = []
            for k in range(1, 9):
                rows = first[:k]
                paid = y[rows] - y[rows+1]
                edge = decode(H[:, :k], H0[:, :k], C[:, :k], R[:k, :k], paid)
                pred = project(edge, i, j, sizes[test])
                # A direct solve on the options must agree with the edge projection.
                direct = (g[np.ix_(q, rows)] - g[np.ix_(q, rows+1)]) @ np.linalg.solve(R[:k, :k], paid)
                centered = direct - np.repeat(np.add.reduceat(direct, local.left)/sizes[test], sizes[test])
                max_error = max(max_error, float(np.max(abs(pred[:, 1] - centered))))
                batch.append(pred)
            forecasts = np.stack(batch, axis=-1).reshape(len(q), -1)
            loss, hit = base.outcomes(y[q], forecasts, local)
            values[rep, test, h] = np.stack((loss, hit, loss >= audit.LARGE), axis=-1).reshape(
                len(local), len(DECODERS), 8, 3)
    if not np.isfinite(values).all() or max_error > 1.e-10:
        raise ValueError("Incomplete forecasts or inconsistent KRR projection")
    return values, max_error


def report(name, idx, menus, values, ref, metrics, contrasts, replay):
    weights = {key: review.weights(menus[key], idx, j) for j, key in enumerate(review.CLUSTERS)}
    means = values.mean(axis=0)
    per = np.concatenate([means, means.mean(axis=-2, keepdims=True)], axis=-2)
    checks = {}
    for i, schedule in enumerate(SCHEDULES):
        for d, method in enumerate(DECODERS):
            for k, budget in enumerate(COSTS):
                row = dict(target=name, schedule=schedule, decoder=method, budget=budget,
                           integrated=budget is None, parents=len(menus))
                for m, endpoint in enumerate(review.ENDPOINTS):
                    current = per[:, i, d, k, m].mean()
                    row[endpoint] = current
                    if method == CONTROL and budget is not None:
                        expected = ref.loc[(name, schedule, budget)]["control_"+endpoint]
                        replay.append(dict(**row_keys(row), endpoint=endpoint, current=current, expected=expected,
                                           match=bool(abs(current-expected) <= audit.TOL)))
                metrics.append(row)
        for method, control in PAIRS:
            primary = (method, control) == (PRIMARY, CONTROL)
            a, b = DECODERS.index(method), DECODERS.index(control)
            delta = per[:, i, a] - per[:, i, b]
            tags = [dict(target=name, schedule=schedule, decoder=method, control=control,
                         budget=k, integrated=k is None, parents=len(menus), primary_pair=primary)
                    for k in COSTS]
            summary = {key: review.intervals(tags, delta, w, key, contrasts) for key, w in weights.items()}
            if primary:
                p, bb = summary["protocol_id"], summary["backbone_id"]
                checks[schedule] = dict(delta=p["delta"], upper=p["upper"], equal_protocol=p["equal"],
                                        equal_backbone=bb["equal"], support=bool(
                                            p["delta"] < -audit.TOL and p["upper"] < 0 and
                                            max(p["equal"], bb["equal"]) < 0))
    return checks


def row_keys(row):
    return {key: row[key] for key in ("target", "schedule", "decoder", "budget")}


def main(out, moments=None, orders=None, threads=1):
    out.mkdir(exist_ok=True, parents=True)
    if (any(out.iterdir()) or threads < 1 or tuple(review.GRID) != tuple(range(2, 17, 2)) or
            base.RIDGE != .25 or study.NBUY != 8 or audit.DRAWS != 5000 or
            audit.TOL != 1.e-7 or base.SOURCES != review.COUNTS):
        raise ValueError("Use a fresh directory, positive thread count and the B89 benchmark")
    plan = dict(primary=PRIMARY, control=CONTROL, schedules=SCHEDULES, decoders=DECODERS,
                comparisons=PAIRS, budgets=review.GRID, ridge=base.RIDGE, draws=audit.DRAWS, seed=review.SEED,
                rule="Integrated regret delta < -1e-7 with negative upper 95% protocol limit and negative "
                     "equal-protocol and equal-backbone deltas on both schedules and both studies.",
                inputs=base.ARCHIVE, b55_crlf_sha256=exchange_orders.OLD_SHA, b89_lf_sha256=path_readout.PIN_LF,
                b87_models=fit.PARAM, b87_null_seed=fit.SEED, self_checks=self_test(),
                code_lf_sha256=lf_sha(Path(__file__)), numpy=np.__version__, pandas=pd.__version__,
                sklearn=sklearn.__version__, rdkit=rdBase.rdkitVersion)
    split.write(out/"decoder_plan.json", plan)
    metrics, bands, replay, checks, error = [], [], [], {}, {}
    with threadpool_limits(limits=threads), TemporaryDirectory() as tmp:
        banks, source = inputs(moments, orders, Path(tmp), threads)
        split.write(out/"decoder_inputs.json", source)
        ref = path_readout.load_reference()
        for name, (idx, frame, menus, ix, bank, blocks) in banks.items():
            values, error[name] = evaluate(frame, menus, ix, bank, blocks)
            checks[name] = report(name, idx, menus, values, ref, metrics, bands, replay)
            print(f"B101 {name} evaluated 100 folds at 8 budgets", flush=True)
    if (len(replay) != 96 or not all(r["match"] for r in replay) or
            len(metrics) != 4*len(DECODERS)*9 or len(bands) != 4*len(PAIRS)*9*2*3 or
            sum(r["primary"] for r in bands) != 4):
        raise ValueError("Incomplete comparisons or changed control values")
    for label, rows in (("means", metrics), ("intervals", bands), ("replay", replay)):
        pd.DataFrame(rows).to_csv(out/f"decoder_{label}.csv", index=False, lineterminator="\n")
    passed = sum(item["support"] for s in checks.values() for item in s.values())
    status = dict(status="OK", checks=checks, passed=passed, internal_support=passed == 4,
                  replays=len(replay), max_projection_error=error, parents=sum(base.SOURCES.values()),
                  sha256_lf={p.name: lf_sha(p) for p in sorted(out.glob("decoder_*"))})
    split.write(out/"decoder_status.json", status)
    print(f"B_MOMENT_DECODER_OK verified={len(replay)}/96 passed={passed}/4", flush=True)
    return status


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--moments", type=Path, help="B87 folder (default trains both directions)")
    parser.add_argument("--orders", type=Path, help="B55 folder or choice_orders_local.json (default rebuilds)")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=1)
    opts = parser.parse_args()
    main(opts.out, opts.moments, opts.orders, opts.threads)
