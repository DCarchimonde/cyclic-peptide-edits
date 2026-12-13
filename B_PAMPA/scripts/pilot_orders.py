"""B80. Commit completions before any evaluation or hindsight calculation."""
import io
import json
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import coverage_challenge as split
import heldout_design as study
import pilot_value as value
import policy_audit as audit
import policy_features as feat
import source_swap
import support_design as base

REPORTS = ("pilot_diagnostics.csv","pilot_orders.json")
FROZEN = "pilot_plans_local.json"
PRIMARY = "conditional_swap"
CONTROLS = ("learned_swap","d_opt_binary","d_opt_exchange","query_trace_binary")
METHODS = (PRIMARY,"blind_swap","flip_second","exchange_pilot","one_step",*CONTROLS)


def acquire(frame,left,prefix):
    """Only two paid, ordered contrasts. Never pass a dataframe to the selector."""
    rows = left[prefix]
    if len(rows)!=2 or len(set(rows))!=2:
        raise ValueError("Invalid pilot size")
    return frame.variant_y.iloc[rows].to_numpy(float)-frame.variant_y.iloc[rows+1].to_numpy(float)


def fold(gram,frame,menus,ids,tag,test,pool,data,prior,draws,check):
    actions,names,roots = data["orders"],data["names"].tolist(),data["controls"]
    left = menus.left.to_numpy()
    sizes = menus["size"].to_numpy()
    q = np.flatnonzero(np.repeat(test,sizes))
    if (not np.array_equal(data["q"],np.flatnonzero(test)) or len(names)!=len(set(names)) or
            len(names)!=len(actions) or prior.queries!=int(test.sum()) or prior.actions!=len(actions)
            or roots.shape!=(4,8) or not np.array_equal(roots[0],actions[0])
            or not all(tuple(x) in set(map(tuple,actions)) for x in roots[:2])):
        raise ValueError("Different B68 actions, query membership or controls")
    # Verify the entire response-free set, including separation from all queries,
    # before acquiring the first observation. All paid pairs use distinct backbones.
    study._checked_orders(menus,test,pool,dict(zip(names,actions,strict=True)),ids,tag)
    prefix = roots[0,:2].copy()
    x = acquire(frame,left,prefix)
    choice,stats = value.select(gram,q,sizes[test],left,actions,prefix,x,draws,check)
    # A separate policy pays for its own exchange pilot. Its responses cannot
    # affect any previously chosen action. No policy can pool the two pilots.
    alt = roots[1,:2].copy()
    shadow,other = value.select(gram,q,sizes[test],left,actions,alt,acquire(frame,left,alt),draws)
    indices = [choice["actual"],choice["blind"],choice["flip"],shadow["actual"],
               choice["one"],names.index(prior["learned_swap"])]
    orders = {m:actions[i] for m,i in zip(METHODS[:6],indices,strict=True)}
    orders.update(dict(zip(CONTROLS[1:],roots[[0,1,3]],strict=True)))
    bills = study._checked_orders(menus,test,pool,orders,ids,tag)
    if (len(bills)!=len(METHODS)*8 or tuple(orders)!=METHODS or
            any(not np.array_equal(orders[m][:2],alt if m=="exchange_pilot" else prefix)
                for m in METHODS[:5])):
        raise ValueError("Unpaid or mismatched pilot")
    report = dict(**tag,queries=int(test.sum()),actions=len(actions),**stats,
          exchange_eligible=other["eligible"],same_second_scramble=choice["check"]==indices[0],
          changed_from_blind=indices[0]!=indices[1],changed_from_greedy=indices[0]!=0,
          changed_from_flip=indices[0]!=indices[2],changed_from_one=indices[0]!=indices[4],
          **{m:names[i] for m,i in zip(METHODS[:6],indices,strict=True)})
    frozen = dict(rep=tag["rep"],block=tag["block"],test=data["q"].tolist(),
                  orders={k:v.tolist() for k,v in orders.items()})
    return frozen,report


def main(out:Path,threads:int):
    meta = json.loads((out/value.REPORTS[0]).read_bytes())
    reports,manifest,folder,b63 = audit.prior()
    decisions = pd.read_csv(io.BytesIO(reports["policy_decisions.csv"])).set_index(audit.INDEX,verify_integrity=True)
    if (meta["status"]!="OK" or len(decisions)!=200 or base.RIDGE!=value.RIDGE or value.P!=2
        or value.K!=feat.K or study.NBUY!=8 or feat.K!=8 or
        feat.CONTROLS!=("d_opt_binary","d_opt_exchange","protocol_exchange","query_trace_binary")
        or source_swap.STRUCTURE!=["pair_id","parent_smiles","variant_smiles","parent_n_idx"]):
        raise ValueError("Unexpected design or archive")
    draws,check = value.normals(value.SEED),value.normals(value.CHECK)
    plans,rows = {},[]
    with threadpool_limits(limits=threads):
        for idx,(name,(frame,menus,ids)) in enumerate(feat.load_inputs().items()):
            gram = base.design_matrix(frame[source_swap.STRUCTURE])
            rng = np.random.default_rng(feat.SEED+idx)
            if b63 is not None and b63[name]["pair_ids"]!=frame.pair_id.tolist():
                raise ValueError("B63 pair list changed")
            folds = []
            for j,(tag,test,pool) in enumerate(study.layouts(idx,name,menus,ids,[])):
                data = (feat.get(folder,manifest,name,j) if folder is not None else
                        feat.fold(gram,menus,test,pool,ids,tag,b63[name]["folds"][j],rng))
                key = tuple(tag[k] for k in audit.INDEX)
                schedule,row = fold(gram,frame,menus,ids,tag,test,pool,data,decisions.loc[key],draws,check)
                folds.append(schedule)
                rows.append(row)
                if j%20==19:
                    print(f"B80 {name} {j+1}/100 folds locked",flush=True)
            plans[name] = dict(pair_ids=frame.pair_id.tolist(),folds=folds)
    if len(rows)!=200 or sum(r["actions"] for r in rows)!=6110:
        raise ValueError("Different action set")
    split.write(out/FROZEN,plans)
    pd.DataFrame(rows).to_csv(out/REPORTS[0],index=False)
    result = dict(status="OK",folds=len(rows),actions=6110,eligible=sum(r["eligible"] for r in rows),
        changed_from_blind=sum(r["changed_from_blind"] for r in rows),
        changed_from_greedy=sum(r["changed_from_greedy"] for r in rows),
        replicate_agreement=sum(r["same_second_scramble"] for r in rows))
    split.write(out/REPORTS[1],dict(**result,methods=METHODS,core_inputs=base.ARCHIVE,prior_pins=audit.PINS,
        plans_sha256=split.sha(out/FROZEN),selection_sha256=split.sha(out/REPORTS[0]),
        primary="Greedy pilot of four variants then one frozen six-pair completion. All eight budgets count.",
        feedback="No future outcomes in acquisition. Flip affects the selector alone. The decoder sees real purchases.",
        note="Model utility is in rescaled units. Scramble 2 is a diagnostic only."))
    print("B_PILOT_ORDERS_OK eligible={eligible}/6110 changes_vs_blind={changed_from_blind}/200 "
          "scramble_agreement={replicate_agreement}/200".format(**result),flush=True)
    return result
