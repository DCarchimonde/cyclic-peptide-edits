"""B_26. Matched binary menus and strong structure-only acquisition comparators.

B_22 layouts are reused without pooling their observations. Every rule buys
eight entire two-site menus on distinct backbones in each block. B_16's query designs see only the
structures of the entire block (including higher-cardinality query menus).
B_21's residual update always excludes donors on a pending query's backbone.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from threadpoolctl import threadpool_limits

import coverage_challenge as split
import measure_reuse as update
import query_design as query
import source_swap
import support_challenge as controls
import support_design as base

NBUY = 8
BUDGET = 2*NBUY
REPS = tuple(range(1,21))
FOCAL = "cover_gap_binary"
MAIN = "query_trace_binary"
ARMS = (FOCAL, MAIN, "query_nearest_binary", "d_opt_binary", "parent_maxmin_binary",
        "margin_binary", "random_binary", "cover_uniform_binary")
EPS = 1e-7


def _cover(gram, starts, sizes, prior, bb, pool):
    """Keep the B_21 query set and cost unit, restrict only what can be bought."""
    u,v = np.asarray([np.argsort(-prior[k:k+n],kind="stable")[:2]+k
                      for k,n in zip(starts,sizes,strict=True)]).T
    cov = query.contrast_kernel(gram,u,v,u,v)
    var = np.maximum(np.diag(cov),0.)
    denom = var[:,None]*(var[None,:]+base.RIDGE)
    affinity = np.divide(cov**2,denom,out=np.zeros_like(cov),where=denom>1e-14)
    affinity[bb[:,None]==bb[None,:]] = 0.
    np.fill_diagonal(affinity,1.)
    def plan(weight):
        ok = np.zeros(len(sizes),dtype=bool)
        ok[pool] = True
        best = np.zeros(len(sizes))
        picks = []
        for _ in range(NBUY):
            gains = (weight @ np.maximum(affinity-best[:,None],0.))/sizes
            k = int(np.argmax(np.where(ok,gains,-np.inf)))
            ok[bb==bb[k]] = False
            picks.append(k)
            best = np.maximum(best,affinity[:,k])
        return np.asarray(picks,dtype=int)
    return plan(1/(1+(prior[u]-prior[v])**2/base.RIDGE)),plan(np.ones(len(sizes)))


def _variance_plans(gram,view,pool):
    # B_16 equations with eight purchases and the common pool of binary menus.
    # Each query parent contributes total weight 1/n across its site pairs.
    # The design calculation can see all structures, never measured outcomes.
    left = view.left.to_numpy()[pool]
    bb = view.backbone_id.to_numpy()[pool]
    u,v,w = query.query_contrasts(view,np.ones(len(view),dtype=bool))
    cov = query.contrast_kernel(gram,left,left+1,left,left+1)
    cross = query.contrast_kernel(gram,u,v,left,left+1)
    qvar = gram[u,u]+gram[v,v]-2*gram[u,v]
    denom = np.maximum(qvar[:,None],0.)*np.maximum(np.diag(cov),0.)[None,:]
    sim = np.clip(np.divide(cross**2,denom,out=np.zeros_like(cross),where=denom>1e-14),0.,1.)
    nearest,trace,dopt = [],[],[]
    best = np.zeros(len(w))
    # Compute D-opt first so trace and nearest have the same fallback as B_16.
    remaining = cov.copy()
    eligible = np.ones(len(pool),dtype=bool)
    for _ in range(NBUY):
        gain = np.diag(remaining).copy()
        gain[~eligible] = -np.inf
        k = int(np.argmax(gain))
        dopt.append(k)
        eligible[bb==bb[k]] = False
        col = remaining[:,k].copy()
        remaining -= np.outer(col,col)/(base.RIDGE+col[k])
    def choose(gain,available):
        j = int(np.argmax(np.where(available,gain,-np.inf)))
        if gain[j] <= np.finfo(float).eps:
            j = next(i for i in dopt if available[i])
        available[bb==bb[j]] = False
        return j
    trace_ok, near_ok = (np.ones(len(pool),dtype=bool) for _ in range(2))
    remaining = cov.copy()
    residual = cross.copy()
    for _ in range(NBUY):
        gain = (w @ (residual**2))/(base.RIDGE+np.diag(remaining))
        k = choose(gain,trace_ok)
        trace.append(k)
        col = remaining[:,k].copy()
        noise = base.RIDGE+col[k]
        residual -= np.outer(residual[:,k].copy(),col)/noise
        remaining -= np.outer(col,col)/noise
        k = choose(w @ np.maximum(sim-best[:,None],0.),near_ok)
        nearest.append(k)
        best = np.maximum(best,sim[:,k])
    return pool[trace],pool[nearest],pool[dopt]


def plans(view,gram,prior,parent_sim,rng):
    sizes = view["size"].to_numpy()
    starts = view.left.to_numpy()
    pool = np.flatnonzero((sizes==2) & view.can_buy.to_numpy())
    bb = view.backbone_id.to_numpy()
    if len(set(bb[pool]))<NBUY:
        raise ValueError("Fewer than eight distinct binary-menu backbones")
    cover,uniform = _cover(gram,starts,sizes,prior,bb,pool)
    trace,nearest,dopt = _variance_plans(gram,view,pool)
    left = starts[pool]
    def first_unique(order):
        chosen = {}
        for i in order:
            chosen.setdefault(bb[i],i)
            if len(chosen)==NBUY:
                return np.asarray(list(chosen.values()),dtype=int)
        raise ValueError("Exhausted binary-menu backbones")
    margin = first_unique(pool[np.lexsort((rng.random(len(pool)),abs(prior[left]-prior[left+1])))])
    random = first_unique(rng.permutation(pool))
    # Uniform first parent, then maximize minimum parent Tanimoto distance.
    order = rng.permutation(pool)
    similarity = parent_sim[np.ix_(order,order)]
    mm = [0]
    closest = similarity[0].copy()
    for _ in range(1,NBUY):
        closest[bb[order]==bb[order[mm[-1]]]] = np.inf
        k = int(np.argmin(closest))
        mm.append(k)
        closest = np.maximum(closest,similarity[k])
    result = dict(zip(ARMS,(cover,trace,nearest,dopt,order[mm],margin,random,uniform),strict=True))
    for ids in result.values():
        if (len(ids)!=NBUY or len(set(bb[ids]))!=NBUY or not np.isin(ids,pool).all()
                or int(sizes[ids].sum())!=BUDGET):
            raise ValueError("Binary acquisition budget mismatch")
    return result


def score(view,gram,prior,y,frozen,tag,var_id,var_graph):
    sizes = view["size"].to_numpy()
    starts = view.left.to_numpy()
    bb = view.backbone_id.to_numpy()
    out = []
    idx = [update.MODES.index(k) for k in ("direct_only","reuse_residual")]
    core = view[["parent_id","group_id","backbone_id","protocol_id","can_buy"]].copy()
    for method,chosen in frozen.items():
        paid = np.column_stack((starts[chosen],starts[chosen]+1)).ravel()
        if len(set(var_id[paid]))!=BUDGET or len(set(var_graph[paid]))!=BUDGET:
            raise ValueError("The chosen slate does not contain 16 distinct variant identities")
        overlap = (np.isin(var_id,var_id[paid]) | np.isin(var_graph,var_graph[paid]))
        any_overlap = np.logical_or.reduceat(overlap,starts)
        # The update receives only eight two-site measurement pairs.
        obs = {k:y[starts[k]:starts[k]+2].copy() for k in chosen}
        prediction,seen,supported = update.reuse(gram,prior,sizes,starts,bb,chosen,obs)
        donors = (bb[:,None]!=bb[chosen][None,:]).sum(axis=1)
        donors[seen] = 0
        if (not np.array_equal(supported,donors>0)
                or not np.array_equal(np.flatnonzero(seen),np.sort(chosen))
                or not any_overlap[seen].all()):
            raise ValueError("Inconsistent cross-backbone support")
        loss,hit = base.outcomes(y,prediction[:,idx],view)
        if not np.isfinite(loss).all() or not np.isfinite(hit).all():
            raise ValueError("Nonfinite evaluation would change a comparison denominator")
        if (np.abs(loss[seen])>base.TOL).any() or (hit[seen]<1-base.TOL).any():
            raise ValueError("Purchased menu does not recover the measured optimum")
        priority = np.zeros(len(sizes),dtype=int)
        priority[chosen] = np.arange(1,NBUY+1)
        out.append(core.assign(**tag,policy=method,options=sizes,measured=seen,order=priority,
                               variant_overlap=any_overlap,
                               other_backbone_donors=donors,direct=loss[:,0],loss=loss[:,1],hit=hit[:,1]))
    return pd.concat(out,ignore_index=True)


def _summary(data,source):
    fixed = data.loc[data.policy.eq(FOCAL)].set_index(["rep","group_id"],verify_integrity=True)
    if (len(fixed)!=base.SOURCES[source]*len(REPS)
            or fixed.groupby(level="group_id").size().ne(len(REPS)).any()):
        raise ValueError("Incomplete repeated evaluation")
    results,libraries,draws = [],[],[]
    for policy in ARMS[1:]:
        alt = data.loc[data.policy.eq(policy)].set_index(["rep","group_id"],verify_integrity=True)
        keys = ["parent_id","block","protocol_id","backbone_id","options","can_buy"]
        if len(alt)!=len(fixed) or not fixed.index.isin(alt.index).all():
            raise ValueError("Missing or extra control parent occurrences")
        alt = alt.reindex(fixed.index)
        if not fixed[keys].equals(alt[keys]):
            raise ValueError("Unpaired evaluation grids")
        common = ~fixed.measured & ~alt.measured
        clean = common & ~fixed.variant_overlap & ~alt.variant_overlap
        for scope,keep in (("all",np.ones(len(fixed),dtype=bool)),("common_unmeasured",common),
                           ("common_no_variant_overlap",clean)):
            a,b = fixed.loc[keep],alt.loc[keep]
            if a.empty:
                raise ValueError("No common unmeasured parents")
            d = a.assign(delta=a.loss-b.loss,delta_hit=a.hit-b.hit)
            reps = d.groupby(level="rep")[["delta","delta_hit"]].mean()
            if len(reps)!=len(REPS):
                raise ValueError("Missing partition in paired evaluation")
            tag = dict(target=source,policy=FOCAL,control=policy,scope=scope,
                       primary=policy==MAIN and scope=="all")
            draws.append(reps.reset_index().assign(**tag))
            groups = d.groupby("protocol_id")
            libs = groups[["delta","delta_hit"]].mean()
            libs["occurrences"] = groups.size()
            denom = (len(d)-libs.occurrences).replace(0,np.nan)
            libs["omit_delta"] = (d.delta.sum()-groups.delta.sum())/denom
            libs["omit_hit"] = (d.delta_hit.sum()-groups.delta_hit.sum())/denom
            if policy==MAIN:
                libraries.append(libs.reset_index().assign(**tag))
            results.append(dict(**tag,occurrences=len(a),parents=a.parent_id.nunique(),
                    common_occurrences=int(common.sum()),clean_occurrences=int(clean.sum()),
                    common_excluded_by_variants=int((common & ~clean).sum()),
                    regret=a.loss.mean(),control_regret=b.loss.mean(),delta_regret=d.delta.mean(),
                    hit=a.hit.mean(),control_hit=b.hit.mean(),delta_hit=d.delta_hit.mean(),
                    direct_only_delta=(a.direct-b.direct).mean(),repeats=len(reps),
                    lower_repeats=int(reps.delta.lt(-EPS).sum()),
                    higher_hit_repeats=int(reps.delta_hit.gt(EPS).sum()),
                    repeat_min=reps.delta.min(),repeat_max=reps.delta.max(),
                    libraries=len(libs),lower_libraries=int(libs.delta.lt(-EPS).sum()),
                    library_equal_delta=libs.delta.mean(),
                    backbone_equal_delta=d.groupby("backbone_id").delta.mean().mean(),
                    omit_min=libs.omit_delta.min(),omit_max=libs.omit_delta.max(),
                    improved_fraction=d.delta.lt(-EPS).mean(),harmed_fraction=d.delta.gt(EPS).mean(),
                    lower=bool(d.delta.mean() < -EPS)))
    return results,libraries,draws


def _identities(frame):
    # A second key checks whether different snapshot identifiers hide the
    # same isomeric graph. Do not strip salts, ionization or stereochemistry.
    cache = {}
    def canonical(smiles):
        if smiles not in cache:
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                raise ValueError("Invalid variant SMILES in B_26")
            for atom in mol.GetAtoms():
                atom.SetAtomMapNum(0)
            cache[smiles] = Chem.MolToSmiles(mol,canonical=True,isomericSmiles=True)
        return cache[smiles]
    if frame.variant_id.isna().any():
        raise ValueError("Missing measured variant identifier")
    return frame.variant_id.to_numpy(),frame.variant_smiles.map(canonical).to_numpy()


def main(out: Path,threads: int):
    out = Path(out)
    out.mkdir(parents=True,exist_ok=True)
    if (threads<1 or base.PRIORS[1]!="chem_site" or split.SEED!=2026121222
            or split.DRAWS!=len(REPS) or base.RIDGE!=.25):
        raise ValueError("Expected the B_22 partitions, prior and update")
    frames,partition,bills = {},{},[]
    data,archived = base.frozen_inputs()
    for idx,source in enumerate(base.SOURCES):
        frame = data.loc[data.source.eq(source)].reset_index(drop=True)
        menus = base.groups(frame,base.SOURCES[source])
        counts = menus["size"].to_numpy()
        if (not menus.index.equals(pd.RangeIndex(len(menus)))
                or not np.array_equal(menus.left.to_numpy(),np.cumsum(counts)-counts)
                or any(not np.array_equal(np.repeat(menus[col].to_numpy(),counts),frame[col].to_numpy())
                       for col in ("group_id","parent_id","backbone_id","protocol_id"))):
            raise ValueError("Menu offsets or identity columns do not match the option order")
        var_id,var_graph = _identities(frame)
        frames[source] = (frame,menus,var_id,var_graph)
        for rep in REPS:
            block = split.layout(menus,idx,rep)
            if (set(block)!=set(range(5))
                    or menus.assign(block=block).groupby("protocol_id").block.nunique().max()!=1):
                raise ValueError("B_22 block membership changed")
            can_buy = np.zeros(len(menus),dtype=bool)
            partition[source,rep] = (block,can_buy)
            for k in range(5):
                local = menus.loc[block==k]
                sizes = local["size"]
                n = int(sizes.eq(2).sum())
                binary = local.loc[sizes.eq(2)]
                left = binary.left.to_numpy()
                n_bb = int(binary.backbone_id.nunique())
                # B_14 already checks that every variant ID has one backbone.
                # Avoid buying unresolved graph aliases. All such parents
                # stay in the target population of every arm.
                sites = np.repeat(block,menus["size"].to_numpy())==k
                identity = pd.DataFrame(dict(graph=var_graph[sites],
                    bb=frame.backbone_id.to_numpy()[sites]))
                span = identity.groupby("graph").bb.nunique()
                aliases = span.index[span.gt(1)].to_numpy()
                duplicate = var_graph[left]==var_graph[left+1]
                usable = ~(duplicate | np.isin(var_graph[left],aliases) | np.isin(var_graph[left+1],aliases))
                can_buy[binary.index.to_numpy()] = usable
                available = int(binary.loc[usable,"backbone_id"].nunique())
                bills.append(dict(target=source,rep=rep,block=k,parents=len(sizes),
                                  binary_menus=n,binary_backbones=n_bb,required=NBUY,
                                  graphs_spanning_backbones=len(aliases),duplicate_binary_pairs=int(duplicate.sum()),
                                  eligible_binary=int(usable.sum()),eligible_backbones=available,
                                  enough=available>=NBUY))
    feasibility = pd.DataFrame(bills)
    feasibility.to_csv(out/"blind_feasibility.csv",index=False)
    failed = int((~feasibility.enough).sum())
    stats = dict(status="REVIEW" if failed else "OK",blocks=len(bills),failed_blocks=failed,
                 targets=len(frames),lower=None,by_target={},budget=BUDGET,menus=NBUY,
                 repeats=len(REPS),primary=MAIN,policies=list(ARMS),seed=split.SEED,
                 focal=FOCAL,primary_scope="all",lower_if_delta_regret_below=-EPS,
                 strict_scope="common_no_variant_overlap",
                 sha256=split.sha(Path(__file__)))
    if failed:
        # Preserve every denominator or return no estimate for either source.
        pd.DataFrame(columns=["target","policy","control","scope","delta_regret"]).to_csv(
            out/"blind_summary.csv",index=False)
        pd.DataFrame(columns=["target","protocol_id","omit_delta"]).to_csv(
            out/"blind_libraries.csv",index=False)
    else:
        results,libraries,draws = [],[],[]
        with threadpool_limits(limits=threads):
            for idx,(source,(frame,menus,var_id,var_graph)) in enumerate(frames.items()):
                y = frame.variant_y.to_numpy(float)
                priors = frame[list(base.PRIORS)].to_numpy(float)
                base.verify_cold(menus,y,priors,archived)
                prior = priors[:,1]
                gram = base.design_matrix(frame[source_swap.STRUCTURE])
                sim = controls.parent_similarity(frame,menus)
                if not np.isfinite(gram).all() or not np.isfinite(sim).all():
                    raise ValueError("Nonfinite structural input")
                parts = []
                for rep in REPS:
                    block,can_buy = partition[source,rep]
                    options = np.repeat(block,menus["size"].to_numpy())
                    for k in range(5):
                        ids = np.flatnonzero(block==k)
                        q = np.flatnonzero(options==k)
                        view = menus.iloc[ids].reset_index(drop=True).copy()
                        view["can_buy"] = can_buy[ids]
                        sizes = view["size"].to_numpy()
                        view["left"] = np.cumsum(sizes)-sizes
                        kernel = gram[np.ix_(q,q)]
                        rng = np.random.default_rng([split.SEED,idx,rep,k,26])
                        frozen = plans(view,kernel,prior[q],sim[np.ix_(ids,ids)],rng)
                        parts.append(score(view,kernel,prior[q],y[q],frozen,
                                           dict(target=source,rep=rep,block=k),var_id[q],var_graph[q]))
                    if rep%5==0:
                        print(f"B_26 {source} {rep}/{len(REPS)}",flush=True)
                table = pd.concat(parts,ignore_index=True)
                table.to_csv(out/f"{source}_blind_parents.csv.gz",index=False)
                rows,libs,reps = _summary(table,source)
                results.extend(rows)
                libraries.extend(libs)
                draws.extend(reps)
                main_row, = [r for r in rows if r["primary"]]
                stats["by_target"][source] = dict(delta_regret=float(main_row["delta_regret"]),
                    delta_hit=float(main_row["delta_hit"]),lower_repeats=int(main_row["lower_repeats"]),
                    lower=bool(main_row["lower"]))
                del table,parts,gram
        stats["lower"] = sum(v["lower"] for v in stats["by_target"].values())
        pd.DataFrame(results).to_csv(out/"blind_summary.csv",index=False)
        pd.concat(libraries,ignore_index=True).to_csv(out/"blind_libraries.csv",index=False)
        pd.concat(draws,ignore_index=True).to_csv(out/"blind_repetitions.csv.gz",index=False)
    split.write(out/"blind_status.json",stats)
    print("B_BLIND_MENU_{status} blocks={blocks} failed={failed_blocks} lower={lower}/{targets}".format(
        **stats),flush=True)
    return stats
