"""B_22–24. Frozen decision rule, identical bills and cross-sublibrary transfer.

Each redraw allocates whole sublibraries to five purchase groups. No measured
response is used to select a layout or to set the slate of any policy.
"""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import traceback
from zipfile import ZipFile, ZIP_DEFLATED

CODE = Path(__file__).resolve().parent
ROOT = CODE.parent
ARCHIVE = ROOT/"results/support_reuse/B21_reuse_blocks.csv"
SEED = 2026121222
DRAWS = 20
CAPS = (4,8,16,32)
FOCUS = 16
REFERENCE_SHA = "f40acbaf516052f1a8a758289d62dacb311b1be840924478fda043f14d4db1bd"
POLICIES = ("cover_gap","margin_matched","random_matched","quota_matched","cover_uniform")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path, obj):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    tmp.replace(path)


def layout(panels, source_index, rep):
    import numpy as np
    import pandas as pd
    import decision_budget
    if rep==0:
        return decision_budget.layout(panels,"shared")[0]
    # Random-order greedy allocation by parent count. A draw never depends on observations.
    protocol = pd.factorize(panels.protocol_id,sort=True)[0]
    sizes = np.bincount(protocol)
    rng = np.random.default_rng([SEED,source_index,rep,22])
    totals = np.zeros(5,dtype=int)
    assignment = np.empty(len(sizes),dtype=int)
    for p in rng.permutation(len(sizes)):
        i = rng.choice(np.flatnonzero(totals==totals.min()))
        assignment[p] = i
        totals[i] += sizes[p]
    if totals.min()<=0:
        raise ValueError("Empty purchase group")
    return assignment[protocol]


def cross_protocol(kernel, prior, counts, starts, bb, protocols, chosen, obs):
    """Keep the paid answers. Exclude same-protocol donors from every remaining decision."""
    import numpy as np
    import measure_reuse as old
    score = prior.copy()
    seen = np.zeros(len(counts),dtype=bool)
    eligible = np.zeros_like(seen)
    seen[chosen] = True
    for k in chosen:
        score[starts[k]:starts[k]+counts[k]] = obs[k]
    # The full B_21 engine also removes donors on the query backbone.
    for protocol in np.unique(protocols[~seen]):
        allowed = chosen[protocols[chosen]!=protocol]
        if not len(allowed):
            continue
        target = (~seen) & (protocols==protocol)
        forecast,_,supported = old.reuse(kernel,prior,counts,starts,bb,allowed,
                                          {i:obs[i] for i in allowed})
        eligible[target] = supported[target]
        use = np.repeat(target,counts)
        score[use] = forecast[use,old.MODES.index("reuse_residual")]
    if not np.allclose(score[np.repeat(~seen & ~eligible,counts)],
                       prior[np.repeat(~seen & ~eligible,counts)],rtol=0,atol=0):
        raise ValueError("No-donor fallback failed")
    return score, eligible


def block_table(view, gram, prior, answers, tag, index):
    import numpy as np
    import pandas as pd
    import coverage_rules
    import measure_reuse as old
    import support_design as base
    sizes = view["size"].to_numpy()
    starts = np.cumsum(sizes)-sizes
    view["left"] = starts
    bb,protocol = view.backbone_id.to_numpy(),view.protocol_id.to_numpy()
    if len(answers)!=int(sizes.sum()) or len(view)<2:
        raise ValueError("Bad option slices")
    # Plans receive no outcomes and are all finalized before the first purchase.
    frozen = {}
    for cap in CAPS:
        rng = np.random.default_rng([SEED,index,tag["rep"],tag["block"],cap,23])
        frozen[cap] = coverage_rules.plans(gram,prior,sizes,starts,bb,protocol,cap,rng)
    core = view[["group_id","protocol_id","backbone_id"]].copy().assign(**tag,options=sizes)
    rows = []
    for cap, plans in frozen.items():
        if set(plans)!=set(POLICIES):
            raise ValueError("Acquisition policy set changed")
        for policy,bought in plans.items():
            obs = {i:answers[starts[i]:starts[i]+sizes[i]].copy() for i in bought}
            pred,seen,supported = old.reuse(gram,prior,sizes,starts,bb,bought,obs)
            if seen.all() or not seen.any() or (seen & supported).any():
                raise ValueError("Bad unmeasured set")
            cross_ok = np.zeros_like(seen)
            names = list(old.MODES)
            if policy=="cover_gap":
                extra,cross_ok = cross_protocol(gram,prior,sizes,starts,bb,protocol,bought,obs)
                if (cross_ok & ~supported).any():
                    raise ValueError("Inconsistent eligible supports")
                pred = np.column_stack([pred,extra])
                names.append("cross_protocol")
            loss,hit = base.outcomes(answers,pred,view)
            if np.any(np.abs(loss[seen])>base.TOL) or np.any(hit[seen]<1-base.TOL):
                raise ValueError("Purchased optima missed")
            priority = np.zeros(len(seen),dtype=int)
            priority[bought] = np.arange(1,len(bought)+1)
            fields = dict(policy=policy,budget=cap,measured=seen,supported=supported,
                          cross_supported=cross_ok,purchase_order=priority)
            for j,mode in enumerate(names):
                fields["loss_"+mode] = loss[:,j]
                fields["hit_"+mode] = hit[:,j]
            rows.append(core.assign(**fields))
    return pd.concat(rows,ignore_index=True)


def replay(part,out):
    import numpy as np
    import pandas as pd
    ref = pd.read_csv(ARCHIVE)
    ref = ref.loc[ref.policy.eq("cover_gap")].set_index(["target","budget","block","mode"],
                                                         verify_integrity=True)
    rows = []
    for (target,cap,block), g in part.loc[part.policy.eq("cover_gap")].groupby(["target","budget","block"]):
        for mode in ("direct_only","reuse_residual","reuse_zero","flat_donor"):
            summary = dict(regret=g["loss_"+mode].mean(),hit=g["hit_"+mode].mean(),
                           mean_spent=g.loc[g.measured,"options"].sum(),measured_fraction=g.measured.mean())
            for metric,val in summary.items():
                old = float(ref.at[(target,cap,block,mode),metric])
                rows.append(dict(target=target,budget=cap,block=block,mode=mode,metric=metric,
                                 observed=val,expected=old,match=bool(np.isclose(val,old,rtol=0,atol=1e-7))))
    checks = pd.DataFrame(rows)
    checks.to_csv(out/"coverage_replay.csv",index=False)
    return dict(replay=int(checks.match.sum()),checks=len(checks))



def draw(cache, rep, idx, source, panels, kernel, prior, y):
    import pandas as pd
    import numpy as np
    path = cache/f"{idx}_{rep:02d}.csv.gz"
    key = path.with_suffix(".sha256")
    if path.exists() and key.exists() and sha(path)==key.read_text(encoding="utf-8").strip():
        return pd.read_csv(path,dtype={k:str for k in ("group_id","backbone_id","protocol_id")},
                           float_precision="round_trip"),True
    membership = layout(panels,idx,rep)
    if panels.assign(fold=membership).groupby("protocol_id").fold.nunique().max()!=1:
        raise ValueError("Split within a sublibrary")
    option_block = np.repeat(membership,panels["size"].to_numpy())
    pieces = []
    for block in range(5):
        q = np.flatnonzero(option_block==block)
        view = panels.loc[membership==block].reset_index(drop=True).copy()
        pieces.append(block_table(view,kernel[np.ix_(q,q)],prior[q],y[q],
                                  dict(rep=rep,target=source,block=block),idx))
    part = pd.concat(pieces,ignore_index=True)
    if (len(part)!=len(panels)*len(POLICIES)*len(CAPS)
            or part.duplicated(["policy","budget","group_id"]).any()):
        raise ValueError("Duplicate or missing menu in redraw")
    tmp = path.with_suffix(".tmp")
    part.to_csv(tmp,index=False,compression="gzip")
    tmp.replace(path)
    key.write_text(sha(path),encoding="utf-8")
    return part,False


def evaluate(out,threads):
    import numpy as np
    import pandas as pd
    import scipy, sklearn
    from threadpoolctl import threadpool_limits
    import coverage_report
    import support_design as base
    import source_swap
    import measure_reuse
    if measure_reuse.MODES!=("direct_only","reuse_residual","reuse_zero","flat_donor"):
        raise ValueError("Unexpected B_21 rules")
    raw = ARCHIVE.read_bytes().replace(b"\r\n",b"\n")
    if REFERENCE_SHA not in (hashlib.sha256(raw).hexdigest(),
                              hashlib.sha256(raw.replace(b"\n",b"\r\n")).hexdigest()):
        raise ValueError("B_21 archive changed. Re-extract results/support_reuse from the same ZIP.")
    code = ["coverage_challenge","coverage_rules","coverage_report","measure_reuse","decision_budget",
            "budget_report","query_design","source_swap","support_challenge","support_design","edit_metrics"]
    plan = dict(seed=SEED,redraws=DRAWS,caps=list(CAPS),focus=FOCUS,reference=REFERENCE_SHA,
                prior="chem_site",ridge=base.RIDGE,policies=list(POLICIES),threads=threads,
                code={s:sha(CODE/(s+".py")) for s in code},archive=base.ARCHIVE,
                versions=[sys.version.split()[0],np.__version__,pd.__version__,scipy.__version__,
                          sklearn.__version__,base.rdBase.rdkitVersion])
    write(out/"coverage_plan.json",plan)
    cache = ROOT/"cache/coverage_challenge"/sha(out/"coverage_plan.json")[:24]
    cache.mkdir(parents=True,exist_ok=True)
    pieces, reused = [],0
    with threadpool_limits(limits=threads):
        data, frozen = base.frozen_inputs()
        for i,source in enumerate(base.SOURCES):
            frame = data.loc[data.source.eq(source)].reset_index(drop=True)
            menus = base.groups(frame,base.SOURCES[source])
            y = frame.variant_y.to_numpy(float)
            priors = frame[list(base.PRIORS)].to_numpy(float)
            base.verify_cold(menus,y,priors,frozen)
            kernel = base.design_matrix(frame[source_swap.STRUCTURE])
            if not np.isfinite(kernel).all() or not np.allclose(kernel,kernel.T):
                raise ValueError("Invalid kernel")
            for rep in range(DRAWS+1):
                part,hit = draw(cache,rep,i,source,menus,kernel,priors[:,1],y)
                reused += int(hit)
                pieces.append(part)
                print(f"B22-24 {source} layout {rep+1}/{DRAWS+1} cached={hit}",flush=True)
            del kernel
    table = pd.concat(pieces,ignore_index=True)
    pieces.clear()
    checks = replay(table.loc[table.rep.eq(0)],out)
    print("B_COVERAGE_REPLAY {replay}/{checks}".format(**checks),flush=True)
    if checks["checks"]!=640 or checks["replay"]!=640:
        return dict(status="REVIEW",**checks,reused=reused,reason="B21_replay_not_verified")
    table.loc[table.measured].to_csv(out/"coverage_purchases.csv.gz",index=False)
    scores = coverage_report.write(out,table)
    print("B_COVERAGE_OK B22_lower={b22_lower}/2 B23_lower={b23_lower}/2 "
          "B24_lower={b24_lower}/2".format(**scores),flush=True)
    return dict(status="OK",**checks,reused=reused,**scores)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--threads",type=int,default=2)
    args = ap.parse_args()
    if args.threads<1:
        ap.error("Choose a positive thread count.")
    out = args.out.resolve()
    out.mkdir(exist_ok=True,parents=True)
    reports = ["coverage_plan.json","coverage_replay.csv","coverage_summary.csv",
               "coverage_equal_cost.csv","coverage_transfer.csv","coverage_libraries.csv"]
    try:
        result = evaluate(out,args.threads)
        if result["status"]=="OK" and any(not (out/f).is_file() for f in reports):
            raise ValueError("Incomplete summary files")
        json.dumps(result,allow_nan=False)
    except (Exception,SystemExit):
        trace = traceback.format_exc()
        print(trace,flush=True)
        (out/"errors.txt").write_text(trace,encoding="utf-8")
        reports.append("errors.txt")
        result = dict(status="REVIEW",error=True)
    files = [out/name for name in reports if (out/name).is_file()]
    write(out/"batch_status.json",dict(result,sha256={f.name:sha(f) for f in files}))
    dest = out/"B_return_22.zip"
    with ZipFile(dest.with_suffix(".tmp"),"w",compression=ZIP_DEFLATED) as z:
        for f in files+[out/"batch_status.json"]:
            z.write(f,f.name)
    dest.with_suffix(".tmp").replace(dest)
    print(f"B_BATCH_{result['status']} replay={result.get('replay',0)}/640",flush=True)
    print(f"B_RETURN={dest}",flush=True)
    return int(result.get("error",False))


if __name__=="__main__":
    sys.exit(main())

