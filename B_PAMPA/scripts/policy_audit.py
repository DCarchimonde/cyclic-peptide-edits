"""B73. Retrospective audit of the B68 actions. Call only after new designs lock.

Use labels to bound *one order per fold* in the finite proposal set. No best
order, proposal identifier or action-specific score is emitted or reused.
"""
import hashlib
import io
import json
from pathlib import Path
from zipfile import BadZipFile, ZipFile

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import coverage_challenge as split
import heldout_design as study
import policy_features as feat
import policy_history as hist
import source_swap
import support_design as base

REPORTS = ("audit_folds.csv", "audit_summary.csv", "audit_status.json")
PINS = {
    "proposal_status.json":"28f81064425c7b7a9eec05f939220ff5f3e2420d94803af2886eac694ab27c5d",
    "policy_decisions.csv":"9db8353bf7ff588b0611e7465a1cd9475ef26f5436e8d6321af799ac383891a0",
    "policy_calibration.csv":"b96160bdd09873291ffa92fd99ded1d58295c1ba42f4e590623327aa902a76d6",
    "policy_effects.csv":"83cf13618f14c08f51631a70d13c4d0551cfbb1e553efd589a961f94b76d7c0b",
}
INDEX = ["target","rep","block"]
TOL = 1.e-7
MEANS = ("greedy_regret","exchange_regret","selected_regret","hindsight_anchor_regret",
         "hindsight_set_regret","hindsight_anchor_gain","hindsight_swap_gain","selector_shortfall",
         "saved","lost","predicted_saved","predicted_lost","predicted_net","realized_net",
         "optimism","realized_vs_exchange","realized_vs_best_anchor")


def matches(raw,pin):
    lf = raw.replace(b"\r\n",b"\n")
    return any(hashlib.sha256(v).hexdigest()==pin for v in (lf,lf.replace(b"\n",b"\r\n")))


def prior():
    root = base.ROOT.parent/"runs"
    fallback = None
    folders = sorted(root.glob("policy-experiment_*"),reverse=True)
    for folder in [*folders,root]:
        try:
            reports = {k:(folder/k).read_bytes() for k in PINS}
            if not all(matches(reports[k],pin) for k,pin in PINS.items()):
                reports = None
        except OSError:
            reports = None
        if reports is None:
            try:
                with ZipFile(folder/"B_return_68.zip") as z:
                    if any(z.getinfo(k).file_size>2_000_000 for k in PINS):
                        continue
                    reports = {k:z.read(k) for k in PINS}
                if not all(matches(reports[k],pin) for k,pin in PINS.items()):
                    continue
            except (OSError,KeyError,BadZipFile):
                continue
        manifest = json.loads(reports["proposal_status.json"])
        if (manifest["core_inputs"]!=base.ARCHIVE or manifest["anchor_sha256"]!=feat.PIN or
                tuple(manifest["controls"])!=feat.CONTROLS or manifest["seed"]!=feat.SEED):
            raise ValueError("Different B68 structural design")
        if all(feat.local(folder,s,j).is_file() for s in base.SOURCES for j in range(100)):
            return reports,manifest,folder,None
        fallback = reports,manifest
    if fallback is not None:
        for path in sorted(root.glob("exchange-experiment_*/"+feat.prev.FROZEN),reverse=True):
            raw = path.read_bytes()
            if matches(raw,feat.PIN):
                return (*fallback,None,json.loads(raw))
    raise FileNotFoundError("Restore the original B68 policy-experiment run with features_local "
                            "or its B_return_68.zip and B63 exchange_plans_local.json under runs")


def greedy_loss(gram,y,menus,test,order):
    """Recover absolute regret independently of the history differences."""
    size = menus["size"].to_numpy()
    q = np.flatnonzero(np.repeat(test,size))
    view = menus.loc[test].reset_index(drop=True).copy()
    view["left"] = np.cumsum(size[test])-size[test]
    starts = menus.left.to_numpy()[order]
    zero = np.zeros((len(y),1))
    batch = []
    for k in range(1,feat.K+1):
        a = starts[:k]
        batch.append(base.adjust(gram,zero,q,a,a+1,y[a]-y[a+1]))
    loss,_ = base.outcomes(y[q],np.concatenate(batch,axis=1),view)
    return float(loss.mean())


def same(x,y,what):
    if not np.allclose(x,y,atol=1.e-9,rtol=0):
        raise ValueError("B73 replay mismatch in "+what)


def fold(tag,test,pool,gram,menus,identity,y,data,decision,old):
    orders,names,q = data["orders"],data["names"].tolist(),data["q"]
    controls = data["controls"][:2]
    where = {tuple(x):i for i,x in enumerate(orders)}
    anchors = [where[tuple(x)] for x in controls]
    selected = names.index(decision["learned_swap"])
    changed = selected not in anchors
    if (not np.array_equal(q,np.flatnonzero(test)) or len(q)!=old.queries or
            len(q)!=decision.queries or len(orders)!=decision.actions or anchors[0]!=0 or
            len(set(names))!=len(where) or len(orders)!=len(where) or
            old["selected"]!=names[selected] or str(decision.off_anchor)!=str(changed) or
            decision.history!=old.history or old.history==tag["target"] or
            np.any(np.min(np.sum(orders[:,None,:]!=controls[None,:,:],axis=2),axis=1)>1)):
        raise ValueError("B68 fold, action set or selection mismatch")
    study._checked_orders(menus,test,pool,dict(zip(names,orders,strict=True)),identity,tag)
    # B69 uses positive and negative parts at each budget before averaging.
    means = hist.changes(gram,menus,y,q,orders).mean(axis=1)
    net = means[:,0]-means[:,1]
    saved,lost = means[selected]
    realized = net[selected]
    predicted = float(decision.predicted_net)
    base_loss = greedy_loss(gram,y,menus,test,orders[0])
    exchange = net[anchors[1]]
    best_anchor = max(0.,exchange)
    best = float(net.max())
    room = best-best_anchor
    missed = best-realized
    if (not np.isfinite(means).all() or room < -TOL or missed < -TOL or base_loss-best < -TOL):
        raise ArithmeticError("Impossible hindsight loss")
    same([saved,lost,realized,predicted-realized],[old.realized_saved,old.realized_lost,
        old.realized_net,old.optimism],"realized benefit")
    same([decision.predicted_saved,decision.predicted_lost,predicted,predicted],
         [old.predicted_saved,old.predicted_lost,old.predicted_net,
          decision.predicted_saved-decision.predicted_lost],"predicted benefit")
    same(realized,best_anchor+room-missed,"value decomposition")
    outside = np.delete(net,np.unique(anchors))
    return dict(**tag,queries=len(q),proposals=len(net),off_anchor=changed,
        extra_proposals=len(outside),extra_better_than_anchors=int(np.sum(outside>best_anchor+TOL)),
        greedy_regret=base_loss,exchange_regret=base_loss-exchange,selected_regret=base_loss-realized,
        hindsight_anchor_regret=base_loss-best_anchor,hindsight_set_regret=base_loss-best,
        hindsight_anchor_gain=best_anchor,hindsight_swap_gain=room,selector_shortfall=missed,
        predicted_saved=decision.predicted_saved,predicted_lost=decision.predicted_lost,
        predicted_net=predicted,saved=saved,lost=lost,realized_net=realized,optimism=predicted-realized,
        realized_vs_exchange=realized-exchange,realized_vs_best_anchor=realized-best_anchor)


def summarize(name,df,reference):
    parents = base.SOURCES[name]
    if (len(df)!=100 or df.queries.sum()!=20*parents or df.rep.nunique()!=20 or
            not df.groupby("rep").queries.sum().eq(parents).all()):
        raise ValueError("Incomplete folds")
    agg = {k:float(np.average(df[k],weights=df.queries)) for k in MEANS}
    for anchor,endpoint in zip(feat.ANCHORS,("greedy_regret","exchange_regret"),strict=True):
        old = reference.loc[(name,anchor)]
        same([agg["selected_regret"],agg[endpoint],agg["selected_regret"]-agg[endpoint]],
             [old.regret,old.control_regret,old.delta_regret],name+" "+anchor)
    changed = df.off_anchor.to_numpy(dtype=bool)
    positive = df.predicted_net.to_numpy()>TOL
    better = df.realized_net.to_numpy()>TOL
    def pct(mask,condition):
        return float(100.*np.mean(mask[condition])) if condition.any() else None
    return dict(target=name,parents=parents,folds=len(df),proposals=int(df.proposals.sum()),
        off_anchor_folds=int(changed.sum()),predicted_positive_folds=int(positive.sum()),
        actual_saving_folds=int(better.sum()),actual_harm_folds=int((df.realized_net < -TOL).sum()),
        pct_folds_saving_vs_greedy=float(100.*better.mean()),
        pct_folds_saving_vs_exchange=float(100.*(df.realized_vs_exchange>TOL).mean()),
        pct_folds_saving_vs_both=float(100.*(df.realized_vs_best_anchor>TOL).mean()),
        pct_predicted_positive_actually_saving=pct(better,positive),
        pct_off_anchor_saving_vs_greedy=pct(better,changed),
        pct_folds_with_room=float(100.*(df.hindsight_swap_gain>TOL).mean()),
        pct_extra_proposals_beating_both=(float(100.*df.extra_better_than_anchors.sum()/
            df.extra_proposals.sum()) if df.extra_proposals.sum() else None),**agg)


def main(out:Path,threads:int):
    reports,manifest,folder,b63 = prior()
    def table(filename):
        return pd.read_csv(io.BytesIO(reports[filename]),float_precision="round_trip")
    decisions = table("policy_decisions.csv").set_index(INDEX,verify_integrity=True)
    calibration = table("policy_calibration.csv").set_index(INDEX,verify_integrity=True)
    effects = table("policy_effects.csv")
    ref = effects[effects.budget.isna() & effects.policy.eq("learned_swap")].set_index(
        ["target","control"],verify_integrity=True)
    if (len(decisions)!=200 or len(calibration)!=200 or feat.K!=8 or base.RIDGE!=.25
            or feat.ANCHORS!=("d_opt_binary","d_opt_exchange") or threads<1):
        raise ValueError("Changed audit protocol")
    rows,summary = [],[]
    with threadpool_limits(limits=threads):
        for idx,(name,(frame,menus,ids)) in enumerate(feat.load_inputs().items()):
            gram = base.design_matrix(frame[source_swap.STRUCTURE])
            y = frame.variant_y.to_numpy(dtype=float)
            rng = np.random.default_rng(feat.SEED+idx)
            if b63 is not None and b63[name]["pair_ids"]!=frame.pair_id.tolist():
                raise ValueError("B63 ordering mismatch")
            subset = []
            for j,(tag,test,pool) in enumerate(study.layouts(idx,name,menus,ids,[])):
                if folder is not None:
                    data = feat.get(folder,manifest,name,j)
                else:
                    data = feat.fold(gram,menus,test,pool,ids,tag,b63[name]["folds"][j],rng)
                key = tuple(tag[k] for k in INDEX)
                subset.append(fold(tag,test,pool,gram,menus,ids,y,data,decisions.loc[key],calibration.loc[key]))
                if j%25==24:
                    print(f"B73 {name} {j+1}/100 retrospective folds",flush=True)
            del gram
            summary.append(summarize(name,pd.DataFrame(subset),ref))
            rows.extend(subset)
    if (len(summary)!=2 or sum(x["proposals"] for x in summary)!=6110 or
            sum(x["off_anchor_folds"] for x in summary)!=176):
        raise ValueError("Original B68 population changed")
    for filename,records in zip(REPORTS[:2],(rows,summary),strict=True):
        pd.DataFrame(records).to_csv(out/filename,index=False)
    result = dict(status="OK",folds=len(rows),studies=len(summary),replayed=4,proposals=6110,
                  reused_features=folder is not None)
    split.write(out/REPORTS[-1],dict(**result,source_pins=PINS,by_study=summary,
        sha256={f:split.sha(out/f) for f in REPORTS[:2]},tolerance=TOL,
        scope="Diagnostic only. Both hindsight minima use query labels, one common order per fold "
              "across all parents and eight budgets. The set includes the two anchors and only the "
              "B68 sampled replacements. Its minimum is optimistically biased and cannot be deployed.",
        identity="Realized net saving vs greedy equals hindsight anchor gain plus hindsight swap "
                 "gain minus selector shortfall. Positive optimism means overprediction.",
        weights="Regret and benefit averages weight by query count. Fold percentages count folds "
                "equally and pool-based percentages count distinct extra orders within each fold. "
                "The same parents recur across repetitions. No independence across folds is assumed."))
    print("B_AUDIT_OK folds={folds} replayed={replayed}/4 proposals={proposals}".format(**result),flush=True)
    return result
