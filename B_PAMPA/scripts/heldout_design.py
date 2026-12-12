"""B_28. Query-aware calibration across disjoint sublibraries at a fixed molecular cost.

Each held-out fold is a fresh decision problem. Known query structures and archived
out-of-series priors can inform purchase designs. Every measured option for that
fold is hidden until scoring. Results are paired over identical complete query sets.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import blind_menu as binary
import coverage_challenge as split
import entity_audit
import measure_reuse as update
import query_design as query
import source_swap
import support_challenge as controls
import support_design as base

BUDGETS = (4, 8, 16)
NBUY = 8
REPS = tuple(range(1, 21))
ARMS = binary.ARMS
POLICIES = (*ARMS, "cold")
FOCAL = "cover_gap_binary"
MAIN = "query_trace_binary"
KEYS = ["parent_id","group_id","backbone_id","protocol_id"]


def identities(frame, menus):
    """Preserve the B_25 convention for stereochemistry and molecular identity."""
    counts = menus["size"].to_numpy()
    if (frame[["parent_id","variant_id"]].isna().any().any()
            or not menus.index.equals(pd.RangeIndex(len(menus)))
            or not np.array_equal(menus.left.to_numpy(),np.cumsum(counts)-counts)
            or any(not np.array_equal(np.repeat(menus[c].to_numpy(),counts),frame[c].to_numpy())
                   for c in KEYS)):
        raise ValueError("Missing identity or unexpected menu order")
    par,var = entity_audit.keys(frame,{})
    left = menus.left.to_numpy()
    if not np.array_equal(np.repeat(par[left],counts),par):
        raise ValueError("Inconsistent graph within a parent menu")
    ids = frame.variant_id.astype(str).to_numpy()
    pids = frame.parent_id.astype(str).to_numpy()
    # B14 guards identifiers. Also exclude ambiguous donor graphs spanning
    # several backbone IDs. All such queries remain in the test population.
    nodes = pd.DataFrame(dict(graph=np.r_[par,var],bb=np.tile(frame.backbone_id.to_numpy(),2)))
    num = nodes.groupby("graph").bb.nunique()
    aliases = set(num.index[num.gt(1)])
    graph_sets, id_sets = [],[]
    for row in menus.itertuples():
        s = slice(row.left,row.left+row.size)
        graph_sets.append({par[row.left],*var[s]})
        id_sets.append({pids[row.left],*ids[s]})
    suitable = np.asarray([len(g)==len(m)==3 and aliases.isdisjoint(g)
                           for g,m in zip(graph_sets,id_sets,strict=True)])
    return graph_sets,id_sets,suitable,ids,var


def layouts(idx,source,menus,identity,records):
    graph_sets,id_sets,suitable,_,_ = identity
    bb = menus.backbone_id.to_numpy()
    sizes = menus["size"].to_numpy()
    proto = menus.protocol_id.to_numpy()
    schedules = []
    for rep in REPS:
        blocks = split.layout(menus,idx,rep)
        if (set(blocks)!=set(range(5))
                or menus.assign(block=blocks).groupby("protocol_id").block.nunique().max()!=1):
            raise ValueError("A B_22 sublibrary straddles test folds")
        for block in range(5):
            test = blocks==block
            q = np.flatnonzero(test)
            graphs = set().union(*(graph_sets[i] for i in q))
            ids = set().union(*(id_sets[i] for i in q))
            binary_pool = np.flatnonzero((~test) & (sizes==2))
            clean_bb = binary_pool[~np.isin(bb[binary_pool],bb[q])]
            clean_ids = np.asarray([k for k in clean_bb if ids.isdisjoint(id_sets[k])],dtype=int)
            clean_graphs = np.asarray([k for k in clean_ids if graphs.isdisjoint(graph_sets[k])],dtype=int)
            pool = clean_graphs[suitable[clean_graphs]]
            n = len(set(bb[pool]))
            if (set(proto[pool]) & set(proto[q]) or set(bb[pool]) & set(bb[q])
                    or any(ids.intersection(id_sets[k]) or graphs.intersection(graph_sets[k]) for k in pool)):
                raise ValueError("A calibration endpoint is present in the query fold")
            tag = dict(target=source,rep=rep,block=block)
            records.append(dict(**tag,parents=len(q),protocols=len(set(proto[q])),
                                binary_other_folds=len(binary_pool),after_backbone=len(clean_bb),
                                after_ids=len(clean_ids),after_graphs=len(clean_graphs),
                                eligible_binary=len(pool),eligible_backbones=n,enough=n>=NBUY))
            schedules.append((tag,test,pool))
    return schedules


def _subtract(cov,k):
    col = cov[:,k].copy()
    cov -= np.outer(col,col)/(base.RIDGE+col[k])


def _choose(gain,bb,ok,fallback=()):
    k = int(np.argmax(np.where(ok,gain,-np.inf)))
    if fallback and gain[k]<=np.finfo(float).eps:
        k = next(j for j in fallback if ok[j])
    if not ok[k] or not np.isfinite(gain[k]):
        raise ValueError("Invalid gain or exhausted purchase pool")
    ok[bb==bb[k]] = False
    return k


def _facility(affinity,weights,bb,fallback):
    best = np.zeros(len(weights))
    ok = np.ones(len(bb),dtype=bool)
    selected = []
    for _ in range(NBUY):
        gain = weights @ np.maximum(affinity-best[:,None],0.)
        k = _choose(gain,bb,ok,fallback)
        selected.append(k)
        best = np.maximum(best,affinity[:,k])
    return selected


def _affinity(gram,u,v,left,dvar):
    cross = query.contrast_kernel(gram,u,v,left,left+1)
    qvar = np.maximum(gram[u,u]+gram[v,v]-2*gram[u,v],0.)
    denom = qvar[:,None]*dvar[None,:]
    scores = np.divide(cross**2,denom,out=np.zeros_like(cross),where=denom>1e-14)
    return cross,np.clip(scores,0.,1.)


def plans(menus,test,pool,gram,prior,parent_sim,rng):
    """Compute all eight orders before looking up the first observed label."""
    bb = menus.backbone_id.to_numpy()[pool]
    left = menus.left.to_numpy()[pool]
    cov = query.contrast_kernel(gram,left,left+1,left,left+1)
    dvar = np.maximum(np.diag(cov),0.)
    remaining = cov.copy()
    ok = np.ones(len(bb),dtype=bool)
    dopt = []
    for _ in range(NBUY):
        k = _choose(np.diag(remaining),bb,ok)
        dopt.append(k)
        _subtract(remaining,k)
    # Each target parent contributes the same total weight, including 3+ options.
    u,v,w = query.query_contrasts(menus,test)
    residual,sim = _affinity(gram,u,v,left,dvar)
    nearest = _facility(sim,w,bb,dopt)
    trace = []
    remaining = cov.copy()
    ok = np.ones(len(bb),dtype=bool)
    for _ in range(NBUY):
        k = _choose((w @ (residual**2))/(base.RIDGE+np.diag(remaining)),bb,ok,dopt)
        trace.append(k)
        residual -= np.outer(residual[:,k].copy(),remaining[:,k])/(base.RIDGE+remaining[k,k])
        _subtract(remaining,k)
    # Coverage considers only the two best cold predictions per test query.
    # All support menus cost two. Buying one never answers a query directly.
    u,v = np.asarray([np.argsort(-prior[i:i+n],kind="stable")[:2]+i for i,n in
                      menus.loc[test,["left","size"]].itertuples(index=False,name=None)]).T
    _,affinity = _affinity(gram,u,v,left,dvar+base.RIDGE)
    cover = _facility(affinity,1/(1+(prior[u]-prior[v])**2/base.RIDGE),bb,dopt)
    uniform = _facility(affinity,np.ones(len(u)),bb,dopt)
    def unique(order):
        chosen = {}
        for i in order:
            chosen.setdefault(bb[i],i)
            if len(chosen)==NBUY:
                return list(chosen.values())
        raise ValueError("Fewer than eight calibration backbones")
    margin = unique(np.lexsort((rng.random(len(bb)),abs(prior[left]-prior[left+1]))))
    random = unique(rng.permutation(len(bb)))
    order = rng.permutation(len(bb))
    similarity = parent_sim[np.ix_(pool[order],pool[order])]
    mm = [0]
    closest = similarity[0].copy()
    for _ in range(1,NBUY):
        closest[bb[order]==bb[order[mm[-1]]]] = np.inf
        k = int(np.argmin(closest))
        mm.append(k)
        closest = np.maximum(closest,similarity[k])
    choices = dict(cover_gap_binary=cover,query_trace_binary=trace,query_nearest_binary=nearest,
                   d_opt_binary=dopt,parent_maxmin_binary=order[mm],margin_binary=margin,
                   random_binary=random,cover_uniform_binary=uniform)
    if set(choices)!=set(ARMS):
        raise ValueError("B_26 policy definitions changed")
    return {key:pool[choices[key]] for key in ARMS}


def _checked_orders(menus,test,pool,orders,identity,tag):
    _,_,_,var_id,var_graph = identity
    starts = menus.left.to_numpy()
    bb = menus.backbone_id.to_numpy()
    rows = []
    for name,chosen in orders.items():
        paid = np.column_stack([starts[chosen],starts[chosen]+1]).ravel()
        if (len(chosen)!=NBUY or len(set(bb[chosen]))!=NBUY or test[chosen].any()
                or not np.isin(chosen,pool).all() or not menus["size"].iloc[chosen].eq(2).all()
                or len(set(var_id[paid]))!=2*NBUY or len(set(var_graph[paid]))!=2*NBUY):
            raise ValueError("B_28 purchase bill or unit of identity changed")
        for order,k in enumerate(chosen,1):
            rows.append(dict(**tag,policy=name,order=order,**menus.loc[k,KEYS].to_dict()))
    return rows


def _predict(gram,prior,q,sizes,bb,paid,donor_bb,values):
    """The only outcomes entering this function are for the purchased variants."""
    ids = np.r_[q,paid]
    counts = np.r_[sizes,np.full(len(donor_bb),2,dtype=int)]
    selection = np.arange(len(sizes),len(counts))
    obs = {k:pair.copy() for k,pair in zip(selection,values.reshape(-1,2),strict=True)}
    if len(np.unique(ids))!=len(ids) or set(bb) & set(donor_bb):
        raise ValueError("Support crossed a held-out query")
    pred,seen,eligible = update.reuse(gram[np.ix_(ids,ids)],prior[ids],counts,np.cumsum(counts)-counts,
                                      np.concatenate([bb,donor_bb]),selection,obs)
    if (not np.array_equal(np.flatnonzero(seen),selection) or not np.array_equal(eligible,~seen)
            or not np.array_equal(pred[:len(q),update.MODES.index("direct_only")],prior[q])):
        raise ValueError("Unexpected donor support or cold prediction")
    return pred[:len(q),update.MODES.index("reuse_residual")]


def evaluate(menus,test,orders,gram,prior,y,tag):
    view = menus.loc[test].reset_index(drop=True).copy()
    sizes = view["size"].to_numpy()
    q = np.flatnonzero(np.repeat(test,menus["size"].to_numpy()))
    view["left"] = np.cumsum(sizes)-sizes
    bb = menus.backbone_id.to_numpy()
    starts = menus.left.to_numpy()
    if len(q)!=sizes.sum():
        raise ValueError("Test menu slice mismatch")
    pred = {}
    for budget in BUDGETS:
        for name,ordered in orders.items():
            chosen = ordered[:budget//2]
            paid = np.column_stack([starts[chosen],starts[chosen]+1]).ravel()
            pred[budget,name] = _predict(gram,prior,q,sizes,bb[test],paid,bb[chosen],y[paid])
        pred[budget,"cold"] = prior[q]
    # Score in a single pass after every policy has returned predictions.
    loss,hit = base.outcomes(y[q],np.column_stack(list(pred.values())),view)
    if not np.isfinite(loss).all() or not np.isfinite(hit).all():
        raise ValueError("Nonfinite held-out metric")
    core = view[KEYS].assign(**tag,options=sizes)
    rows = core.iloc[np.tile(np.arange(len(core)),len(pred))].reset_index(drop=True)
    rows["budget"] = np.repeat([b for b,_ in pred],len(view))
    rows["policy"] = np.repeat([arm for _,arm in pred],len(view))
    rows["loss"] = loss.T.ravel()
    rows["hit"] = hit.T.ravel()
    return rows


def summarize(table,source):
    idx = ["rep","group_id"]
    expected = len(REPS)*base.SOURCES[source]
    if (len(table)!=expected*len(POLICIES)*len(BUDGETS)
            or table.duplicated(idx+["policy","budget"]).any()):
        raise ValueError("Duplicate or missing query occurrence")
    fixed = table.loc[table.policy.eq("cold") & table.budget.eq(BUDGETS[-1])].set_index(idx)
    if (len(fixed)!=expected or fixed.groupby(level="group_id").size().ne(len(REPS)).any()
            or fixed.groupby(level="rep").size().ne(base.SOURCES[source]).any()
            or fixed.groupby(level="group_id")[["loss","hit"]].nunique().gt(1).any().any()):
        raise ValueError("Query population or cold outcomes changed by fold")
    same = ["parent_id","protocol_id","backbone_id","options","block"]
    result = []
    for budget in BUDGETS:
        arms = {}
        for policy in POLICIES:
            data = table.loc[table.policy.eq(policy) & table.budget.eq(budget)].set_index(idx)
            if len(data)!=expected or not fixed.index.isin(data.index).all():
                raise ValueError("Methods did not see a common test set")
            data = data.reindex(fixed.index)
            if not data[same].equals(fixed[same]):
                raise ValueError("Mismatched folds or parent identity")
            arms[policy] = data
        if not arms["cold"][["loss","hit"]].equals(fixed[["loss","hit"]]):
            raise ValueError("Cold comparator changed across budgets")
        a = arms[FOCAL]
        for policy,b in arms.items():
            if policy==FOCAL:
                continue
            delta = a.loss-b.loss
            dh = a.hit-b.hit
            by_rep = delta.groupby(level="rep").mean()
            libs = delta.groupby(a.protocol_id).agg(["sum","size","mean"])
            omit = (delta.sum()-libs["sum"])/(len(delta)-libs["size"]).replace(0,np.nan)
            result.append(dict(target=source,policy=FOCAL,control=policy,budget=budget,
                               primary=budget==16 and policy==MAIN,
                               occurrences=len(a),parents=a.parent_id.nunique(),
                               libraries=len(libs),backbones=a.backbone_id.nunique(),
                               regret=a.loss.mean(),control_regret=b.loss.mean(),delta_regret=delta.mean(),
                               hit=a.hit.mean(),control_hit=b.hit.mean(),delta_hit=dh.mean(),
                               repeats=len(by_rep),lower_repeats=int(by_rep.lt(-binary.EPS).sum()),
                               higher_hit_repeats=int(dh.groupby(level="rep").mean().gt(binary.EPS).sum()),
                               repeat_min=by_rep.min(),repeat_max=by_rep.max(),
                               protocol_equal_delta=libs["mean"].mean(),
                               backbone_equal_delta=delta.groupby(a.backbone_id).mean().mean(),
                               omit_min=omit.min(),omit_max=omit.max(),
                               lower=bool(delta.mean() < -binary.EPS)))
    return result


def main(out:Path,threads:int):
    out = Path(out)
    out.mkdir(parents=True,exist_ok=True)
    if (threads<1 or base.PRIORS[1]!="chem_site" or base.RIDGE!=0.25 or split.SEED!=2026121222
            or split.DRAWS!=len(REPS) or len(set(ARMS))!=8 or NBUY*2!=BUDGETS[-1]):
        raise ValueError("B_28 requires the original partitions, policies and prior")
    files = [out/f for f in ("heldout_parents.csv.gz","heldout_purchases.csv.gz")]
    if any(f.exists() for f in files):
        raise FileExistsError("Use a new output directory for held-out comparisons")
    data,archived = base.frozen_inputs()
    tables,records = {},[]
    for idx,source in enumerate(base.SOURCES):
        frame = data.loc[data.source.eq(source)].reset_index(drop=True)
        menus = base.groups(frame,base.SOURCES[source])
        identity = identities(frame,menus)
        tables[source] = frame,menus,identity,layouts(idx,source,menus,identity,records)
    audit = pd.DataFrame(records)
    if len(audit)!=200 or audit.duplicated(["target","rep","block"]).any():
        raise ValueError("Incomplete test layouts")
    audit.to_csv(out/"heldout_feasibility.csv",index=False)
    failed = int((~audit.enough).sum())
    stats = dict(status="REVIEW" if failed else "OK",targets=len(tables),repeats=len(REPS),
                 blocks=len(records),failed_blocks=failed,budgets=list(BUDGETS),primary_budget=16,
                 prior="chem_site",policies=list(POLICIES),focal=FOCAL,primary=MAIN,lower=None,
                 seed=split.SEED,min_eligible_backbones=int(audit.eligible_backbones.min()),
                 unit="separate budget per test fold, nested purchases, cold spends zero",by_target={},
                 code_sha256=split.sha(Path(__file__)))
    if failed:
        pd.DataFrame(columns=["target","policy","control","budget","primary","delta_regret"]).to_csv(
            out/"heldout_summary.csv",index=False)
    else:
        summaries,purchases,results = [],[],[]
        with threadpool_limits(limits=threads):
            for idx,(source,(frame,menus,identity,schedules)) in enumerate(tables.items()):
                priors = frame[list(base.PRIORS)].to_numpy(float)
                prior = priors[:,1]
                gram = base.design_matrix(frame[source_swap.STRUCTURE])
                sim = controls.parent_similarity(frame,menus)
                if not np.isfinite(gram).all() or not np.isfinite(sim).all():
                    raise ValueError("Nonfinite structural comparisons")
                fixed = []
                for tag,test,pool in schedules:
                    rng = np.random.default_rng([split.SEED,idx,tag["rep"],tag["block"],28])
                    orders = plans(menus,test,pool,gram,prior,sim,rng)
                    purchases.extend(_checked_orders(menus,test,pool,orders,identity,tag))
                    fixed.append((tag,test,orders))
                print(f"B_28 {source} froze {len(fixed)} sets of purchase orders",flush=True)
                y = frame.variant_y.to_numpy(float)
                base.verify_cold(menus,y,priors,archived)
                parts = []
                for tag,test,orders in fixed:
                    parts.append(evaluate(menus,test,orders,gram,prior,y,tag))
                    if len(parts)%25==0:
                        print(f"B_28 {source}: {len(parts)}/{len(fixed)} folds",flush=True)
                table = pd.concat(parts,ignore_index=True)
                rows = summarize(table,source)
                summaries.extend(rows)
                results.append(table)
                primary, = [r for r in rows if r["primary"]]
                stats["by_target"][source] = dict(delta_regret=float(primary["delta_regret"]),
                    delta_hit=float(primary["delta_hit"]),lower_repeats=primary["lower_repeats"],
                    lower=primary["lower"])
                del gram,sim,table,parts
        stats["lower"] = sum(v["lower"] for v in stats["by_target"].values())
        pd.DataFrame(summaries).to_csv(out/"heldout_summary.csv",index=False)
        compression = {"method":"gzip","compresslevel":2,"mtime":1}
        pd.concat(results,ignore_index=True).to_csv(files[0],index=False,compression=compression.copy())
        pd.DataFrame(purchases).to_csv(files[1],index=False,compression=compression.copy())
        stats["sha256"] = {f.name:split.sha(f) for f in files+[out/"heldout_summary.csv",out/"heldout_feasibility.csv"]}
    split.write(out/"heldout_status.json",stats)
    print("B_HELDOUT_{status} folds={blocks} failed={failed_blocks} lower={lower}/{targets}".format(
        **stats),flush=True)
    return stats

