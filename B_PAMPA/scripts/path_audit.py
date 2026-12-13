"""B96. Diagnose first-pair concentration and realized loss after B95.

The entire eligible pool is decoded only after purchases are frozen and scored.
No reference IDs, individual reference scores or structures leave this module.
"""
from collections import Counter
import json
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import coverage_challenge as split
import heldout_design as study
import path_orders as design
import path_readout as readout
import policy_features as feat
import query_design as query
import source_swap
import support_design as base
import transport_moments as fit


REPORTS = ("path_audit_folds.csv", "path_concentration.csv", "path_tails.csv",
           "path_audit_status.json")
PERCENT = (1, 5, 10)
METHODS = ("balanced_path", "free_path", "locked_transfer", "locked_volume", "rank_sum",
           "geometry_path", "transport_dp", "d_opt_dp", "d_opt_binary", "d_opt_exchange")
LOSS_DIGITS = 10
SCORE_DIGITS = 12


def top_mass(values, percent):
    """Largest values first. Split the last place uniformly over all ties."""
    n = len(values)
    k = (n*percent-1)//100
    cut = -np.partition(-values, k)[k]
    above = values > cut
    tied = values == cut
    mass = n*percent/100.
    inclusion = above.astype(float) + tied*((mass-above.sum())/tied.sum())
    if (not np.isclose(inclusion.sum(), mass, atol=1.e-10, rtol=0)
            or inclusion.min() < 0 or inclusion.max() > 1):
        raise ArithmeticError("Invalid fractional inclusion mass")
    return inclusion


def realized(gram, menus, test, pool, index, real, y):
    """B92 one-pair score and exact B95 decoder over all eligible references."""
    owner, u, v, ref, left = index
    take = np.flatnonzero(test[owner])
    pos = np.searchsorted(ref, pool)
    if (len(pool) < study.NBUY or (np.diff(pool) <= 0).any() or (pos >= len(ref)).any()
            or not np.array_equal(ref[pos], pool)):
        raise ValueError("Different audit pool")
    size = menus["size"].to_numpy()
    count = size[owner[take]]
    weights = np.where(count == 2, 1., 3./(count*(count-1))) / test.sum()
    a = left[pos]
    c = query.contrast_kernel(gram, u[take], v[take], a, a+1)
    score = weights @ (np.sign(c)*real[np.ix_(take, pos)])
    q = np.flatnonzero(np.repeat(test, size))
    var = gram[a, a] + gram[a+1, a+1] - 2*gram[a, a+1] + base.RIDGE
    decoded = (gram[np.ix_(q, a)] - gram[np.ix_(q, a+1)]) * ((y[a]-y[a+1])/var)
    view = menus.loc[test].reset_index(drop=True).copy()
    view["left"] = np.cumsum(size[test])-size[test]
    loss, _ = base.outcomes(y[q], decoded, view)
    if (not np.isfinite(loss).all() or not np.isfinite(score).all()
            or score.shape != (len(pool),) or loss.shape != (test.sum(), len(pool))):
        raise ValueError("Incomplete pool diagnostics")
    return score, loss


def diagnose(tag, pool, orders, observed, score, loss):
    selected = np.asarray([orders[m][0] for m in METHODS])
    col = np.searchsorted(pool, selected)
    if ((col >= len(pool)).any() or not np.array_equal(pool[col], selected)
            or not np.allclose(loss[:, col], observed, atol=1.e-8, rtol=0)):
        raise ArithmeticError("First-pair replay differs from B95")
    regret = loss.mean(axis=0)
    rounded = np.round(regret, LOSS_DIGITS)
    pool_mean = float(regret.mean())
    common = dict(**tag, queries=len(loss), pool=len(pool), pool_loss=pool_mean)
    rows, tails, oracle = [], [], {}
    for pct in PERCENT:
        # Exact percent mass even when a tail contains fewer than two pairs.
        predicted = top_mass(np.round(score, SCORE_DIGITS), pct)
        oracle[pct] = top_mass(-rounded, pct)
        selected_loss = np.average(regret, weights=predicted)
        best_loss = np.average(regret, weights=oracle[pct])
        tails.append(dict(**common, percent=pct, score_tail_loss=selected_loss,
                          gain_vs_pool=pool_mean-selected_loss, oracle_loss=best_loss,
                          gap_to_oracle=selected_loss-best_loss,
                          true_tail_share=np.average(oracle[pct], weights=predicted),
                          uniform_share=pct/100.))
    for method, j in zip(METHODS, col, strict=True):
        better = int((rounded < rounded[j]).sum())
        tied = int((rounded == rounded[j]).sum())
        worse = len(pool)-better-tied
        rows.append(dict(**common, policy=method, selected_loss=regret[j],
                         gain_vs_pool=pool_mean-regret[j], better=better, tied=tied, worse=worse,
                         best_tie=better == 0, worst_tie=worse == 0,
                         percentile_from_best=100*(better+.5*(tied-1))/(len(pool)-1),
                         **{f"true_top_{pct}pct":oracle[pct][j] for pct in PERCENT}))
    return rows, tails


def weighted(part, columns):
    return {k:np.average(part[k], weights=part.queries) for k in columns}


def check_folds(name, part):
    if (len(part) != 100 or part.duplicated(["rep", "block"]).any()
            or part.rep.nunique() != 20 or not part.groupby("rep").queries.sum().eq(base.SOURCES[name]).all()):
        raise ValueError("Incomplete audit folds")


def summarize(rows, tails, available, usage):
    concentration, tail_rows = [], []
    metrics = ("selected_loss", "pool_loss", "gain_vs_pool", "percentile_from_best")
    metrics += tuple(f"true_top_{pct}pct" for pct in PERCENT)
    for (name, method), part in pd.DataFrame(rows).groupby(["target", "policy"]):
        check_folds(name, part)
        counts = usage[name, method]
        total = sum(counts.values())
        if total != len(part) or any(n > available[name][i] for i, n in counts.items()):
            raise ValueError("Invalid eligibility denominator")
        peak = max(counts.values())
        modes = [i for i, n in counts.items() if n == peak]
        exposure = sum(available[name][i] for i in modes)
        hhi = sum((n/total)**2 for n in counts.values())
        concentration.append(dict(target=name, policy=method, folds=total, distinct=len(counts),
            top_count=peak, top_share=peak/total, tied_modes=len(modes),
            top_available_rate=exposure/(total*len(modes)),
            top_when_available=peak*len(modes)/exposure, hhi=hhi, effective=1./hhi,
            best_tie_folds=int(part.best_tie.sum()), worst_tie_folds=int(part.worst_tie.sum()),
            lower_than_pool_folds=int((part.gain_vs_pool > 1.e-10).sum()),
            **weighted(part, metrics)))
    for (name, pct), part in pd.DataFrame(tails).groupby(["target", "percent"]):
        check_folds(name, part)
        tail_rows.append(dict(target=name, score="real", percent=pct, folds=len(part),
            lower_than_pool_folds=int((part.gain_vs_pool > 1.e-10).sum()),
            **weighted(part, ("score_tail_loss", "pool_loss", "gain_vs_pool", "oracle_loss",
                              "gap_to_oracle", "true_tail_share", "uniform_share"))))
    return concentration, tail_rows


def main(out: Path, threads: int):
    out = Path(out)
    status = json.loads((out/readout.REPORTS[-1]).read_bytes())
    commit = json.loads((out/design.REPORTS[1]).read_bytes())
    path = out/design.FROZEN
    if (threads < 1 or tuple(design.METHODS) != METHODS or commit["methods"] != list(METHODS)
            or status["status"] != "OK" or commit["status"] != "OK"
            or not split.sha(path) == status["plan_sha256"] == commit["plans_sha256"]
            or not split.sha(out/design.REPORTS[0]) == status["selection_sha256"] == commit["selection_sha256"]):
        raise ValueError("Missing or changed B94/B95 artifacts")
    plans = json.loads(path.read_bytes())
    folder, _, meta = design.prior()
    if (meta["status"] != "OK" or set(plans) != set(base.SOURCES)
            or split.sha(folder/fit.REPORTS[1]) != commit["model_sha256"]):
        raise ValueError("Incompatible reference moments")
    rows, tails, available, usage = [], [], {}, {}
    with threadpool_limits(limits=threads):
        for idx, (name, (frame, menus, ids)) in enumerate(feat.load_inputs().items()):
            ledger_path = out/(name+"_losses_local.npz")
            bank_path = fit.path(folder, name)
            saved = plans[name]
            if (split.sha(ledger_path) != status["ledger_sha256"][name]
                    or split.sha(bank_path) != meta["hashes"][name]
                    or saved["pair_ids"] != frame.pair_id.tolist()):
                raise ValueError("Changed ledger, moments or row identities")
            with np.load(ledger_path, allow_pickle=False) as ledger:
                if (tuple(ledger["methods"]) != METHODS or ledger["budgets"].tolist() != list(range(2,17,2))
                        or ledger["endpoints"][0] != "regret"
                        or not np.array_equal(ledger["parents"], menus.parent_id.to_numpy(dtype=str))):
                    raise ValueError("Changed ledger axes")
                values = ledger["values"][:, :, :, 0, 0]
            if values.shape != (20, len(menus), len(METHODS)):
                raise ValueError("Invalid first-pair ledger")
            with np.load(bank_path, allow_pickle=False) as z:
                if (str(z["target"].item()) != name
                        or not np.array_equal(z["pair_ids"], frame.pair_id.to_numpy(dtype=str))):
                    raise ValueError("Changed moment direction or rows")
                real = z["real"]
            gram = base.design_matrix(frame[source_swap.STRUCTURE])
            index = fit.indexing(menus, ids)
            y = frame.variant_y.to_numpy(float)
            available[name] = Counter()
            for method in METHODS:
                usage[name, method] = Counter()
            layouts = study.layouts(idx, name, menus, ids, [])
            for (tag, test, pool), frozen in zip(layouts, saved["folds"], strict=True):
                orders = frozen["orders"]
                if (tuple(orders) != METHODS or frozen["rep"] != tag["rep"]
                        or frozen["block"] != tag["block"] or frozen["test"] != np.flatnonzero(test).tolist()):
                    raise ValueError("Changed audit fold")
                score, loss = realized(gram, menus, test, pool, index, real, y)
                observed = values[tag["rep"]-1, test]
                diagnostics, tail = diagnose(tag, pool, orders, observed, score, loss)
                rows.extend(diagnostics)
                tails.extend(tail)
                available[name].update(pool.tolist())
                for method in METHODS:
                    usage[name, method][orders[method][0]] += 1
    concentration, tail_rows = summarize(rows, tails, available, usage)
    if (len(rows) != 2000 or len(concentration) != 20 or len(tail_rows) != 6
            or split.sha(path) != status["plan_sha256"]):
        raise ValueError("Incomplete B96 audit")
    for filename, records in zip(REPORTS[:3], (rows, concentration, tail_rows), strict=True):
        pd.DataFrame(records).to_csv(out/filename, index=False)
    result = dict(status="OK", folds=len(rows)//len(METHODS), replayed=len(rows))
    split.write(out/REPORTS[-1], dict(**result, plan_sha256=status["plan_sha256"],
        sha256={k:split.sha(out/k) for k in REPORTS[:3]}, moment_hashes=meta["hashes"],
        note="Post-readout first-pair diagnostics only. Neither models nor policies change. "
             "Use one vote per fold for concentration. HHI is the sum of squared selection shares. "
             "Effective count equals 1/HHI. If multiple references tie for most frequent, average "
             "availability across them and pool their selections over eligible opportunities. "
             "Weight loss, rank and tail summaries by query count. Gains are pool minus selected loss. "
             "Rank by mean regret within the eligible pool. Midrank percentile runs from 0 best to "
             "100 worst. Ties use 10 decimal places for regret and 12 for the B92 real score. "
             "Top fractions allocate exact mass across tied boundaries. True top means lowest "
             "realized regret. Score tails use highest predicted one-pair utility and compare "
             "mean regret with uniform and oracle averages. All tail figures are hindsight only. "
             "Repeated folds are dependent. This is not an independent validation or a new gate."))
    print("B_PATH_AUDIT_OK folds={folds} replayed={replayed}".format(**result), flush=True)
    return result
