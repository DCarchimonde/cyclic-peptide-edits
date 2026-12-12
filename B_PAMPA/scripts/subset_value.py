"""B_38. Exact subset diagnostics for three frozen eight-pair acquisition orders.

A positive value denotes lower test regret. Subsets are conditional on the eight
pairs already selected for a fold. No policy can consult these attributions.
"""
from pathlib import Path
import hashlib
from math import comb

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import coverage_challenge as split
import cluster_review as audit
import heldout_design as study
import source_swap
import support_challenge as controls
import support_design as base

POLICIES = ("query_trace_binary","query_nearest_binary","cover_gap_binary")
ARCHIVE = "672eb14e540f202b5d8cc4ebdfbccf7721995684a42beb60b8596ea6c310eb42"
EPS = 1.e-7
N = 8
MASK = np.arange(1 << N)
BITS = 1 << np.arange(N)
ACTIVE = (MASK[:,None] & BITS) != 0
SIZE = ACTIVE.sum(axis=1)
PREFIX = (1 << np.arange(N+1))-1
# Each predecessor-set size receives equal weight for a given donor.
WEIGHT = np.array([1./(N*comb(N-1,int(k))) if k<N else 0. for k in SIZE])
PREDECESSOR = (~ACTIVE)*WEIGHT[:,None]


def _reference():
    path = base.ROOT/"decision_transfer/kg_curves.csv"
    lf = path.read_bytes().replace(b"\r\n",b"\n")
    if ARCHIVE not in [hashlib.sha256(b).hexdigest() for b in (lf,lf.replace(b"\n",b"\r\n"))]:
        raise ValueError("Restore the frozen B_32 kg_curves.csv from the project ZIP")
    return pd.read_csv(path).set_index(["target","policy","budget"],verify_integrity=True)


def _predict(gram,prior,q,left,observed):
    """Solve the dual directly. Excluded contrasts have zero RHS and no cross terms."""
    right = left+1
    k = (gram[np.ix_(left,left)]-gram[np.ix_(left,right)]
         -gram[np.ix_(right,left)]+gram[np.ix_(right,right)])
    cross = gram[np.ix_(q,left)]-gram[np.ix_(q,right)]
    residual = observed[:,0]-observed[:,1]-(prior[left]-prior[right])
    system = ACTIVE[:,:,None]*k[None,:,:]*ACTIVE[:,None,:] + base.RIDGE*np.eye(N)
    beta = np.linalg.solve(system,(ACTIVE*residual)[:,:,None])[:,:,0]
    if np.any(np.abs(beta[~ACTIVE])>1.e-10):
        raise ValueError("A held-out donor contributed to a masked solve")
    pred = prior[q,None] + cross@beta.T
    # Squared cosine is unchanged by reversing a contrast. A null contrast
    # shares zero directional information under this definition.
    v = np.maximum(np.diag(k),0.)
    den = np.outer(v,v)
    similarity = np.divide(k*k,den,out=np.zeros_like(k),where=den>1.e-14).clip(0.,1.)
    np.fill_diagonal(similarity,0.)
    return pred,similarity.sum(axis=1)/(N-1)


def _fold(tag,menus,test,order,gram,prior,y,curves,donors,folds):
    view = menus.loc[test].reset_index(drop=True).copy()
    sizes = view["size"].to_numpy()
    q = np.flatnonzero(np.repeat(test,menus["size"].to_numpy()))
    view["left"] = np.cumsum(sizes)-sizes
    left = menus.left.to_numpy()[order]
    paid = np.column_stack([left,left+1])
    if len(q)!=sizes.sum() or np.intersect1d(q,paid).size:
        raise ValueError("Calibration and test options overlap")
    pred,red = _predict(gram,prior,q,left,y[paid])
    loss,hits = base.outcomes(y[q],pred,view)
    if loss.shape!=(len(view),len(MASK)) or not np.isfinite(loss).all() or not np.isfinite(hits).all():
        raise ValueError("Missing subset outcomes")
    regret,hit = loss.mean(axis=0),hits.mean(axis=0)
    large = (loss>=audit.LARGE).mean(axis=0)
    gain = regret[:,None]-regret[MASK[:,None] | BITS]
    phi = (gain*PREDECESSOR).sum(axis=0)
    err = float(abs(phi.sum()-(regret[0]-regret[-1])))
    if err>1.e-10:
        raise ValueError("Shapley contributions did not sum to the observed gain")
    tag = dict(**tag,parents=len(view))
    for k,prefix in enumerate(PREFIX):
        subset = SIZE==k
        curves.append(dict(**tag,pairs=k,prefix_regret=regret[prefix],subset_regret=regret[subset].mean(),
                           prefix_hit=hit[prefix],subset_hit=hit[subset].mean(),
                           prefix_large_loss=large[prefix],subset_large_loss=large[subset].mean()))
    loo = regret[(len(MASK)-1) ^ BITS]-regret[-1]
    single = regret[0]-regret[BITS]
    # Report all positions regardless of the sign. Split redundancy within
    # the frozen order using only structure, with ties in the lower stratum.
    for j in range(N):
        donors.append(dict(**tag,position=j+1,redundancy=red[j],stratum=(
            "above_mean" if red[j]>red.mean()+1.e-12 else "at_or_below_mean"),
            shapley=phi[j],harmful=float(phi[j]<-EPS),helpful=float(phi[j]>EPS),
            leave_one_out_gain=loo[j],singleton_gain=single[j],
            prefix_gain=regret[PREFIX[j]]-regret[PREFIX[j+1]]))
    folds.append(dict(**tag,cold=regret[0],full=regret[-1],gain=regret[0]-regret[-1],
                      negative_count=int((phi<-EPS).sum()),positive_count=int((phi>EPS).sum()),
                      min_shapley=phi.min(),max_shapley=phi.max(),sum_negative=np.minimum(phi,0.).sum(),
                      sum_positive=np.maximum(phi,0.).sum(),efficiency_abs=err))


def _summaries(curves,donors,ref):
    rows,roles = [],[]
    checks = replay = 0
    cols = ["prefix_regret","subset_regret","prefix_hit","subset_hit","prefix_large_loss","subset_large_loss"]
    data = pd.DataFrame(curves)
    for (target,policy),part in data.groupby(["target","policy"],sort=False):
        previous = None
        for k,g in part.groupby("pairs",sort=True):
            w = g.parents.to_numpy(float)
            if (len(g)!=100 or g.duplicated(["rep","block"]).any()
                    or w.sum()!=base.SOURCES[target]*len(study.REPS)):
                raise ValueError("Missing fold observations")
            r = dict(zip(cols,np.average(g[cols],axis=0,weights=w),strict=True))
            if k==0 or 2*k in study.BUDGETS:
                name = policy if k else "cold"
                for cap in ((2*k,) if k else study.BUDGETS):
                    record = ref.loc[(target,name,cap)]
                    if int(record.parents)!=base.SOURCES[target] or int(record.paid)!=2*k:
                        raise ValueError("B_32 reference population or spend changed")
                    for field in ("regret","hit","large_loss"):
                        checks += 1
                        replay += int(abs(r["prefix_"+field]-record[field])<=EPS)
            rows.append(dict(target=target,policy=policy,pairs=k,paid=2*k,subsets=comb(N,k),
                parents=base.SOURCES[target],layouts=len(study.REPS),**r,
                prefix_minus_subset=r["prefix_regret"]-r["subset_regret"],
                prefix_gain_from_last_pair=previous["prefix_regret"]-r["prefix_regret"] if k else None,
                expected_gain_from_last_pair=previous["subset_regret"]-r["subset_regret"] if k else None))
            previous = r
    raw = pd.DataFrame(donors)
    for (target,policy),g in raw.groupby(["target","policy"],sort=False):
        if len(g)!=800 or g.duplicated(["rep","block","position"]).any():
            raise ValueError("Missing donor attributions")
        for by,parts in (("all",[("all",g)]),("position",g.groupby("position")),("redundancy",g.groupby("stratum"))):
            for value,arm in parts:
                fields = ["shapley","harmful","helpful","leave_one_out_gain","singleton_gain","prefix_gain","redundancy"]
                avg = np.average(arm[fields],axis=0,weights=arm.parents)
                roles.append(dict(target=target,policy=policy,grouping=by,level=value,donor_slots=len(arm),
                    parent_weight=arm.parents.sum(),mean_shapley=avg[0],harmful_share=avg[1],helpful_share=avg[2],
                    mean_leave_one_out_gain=avg[3],mean_singleton_gain=avg[4],mean_prefix_gain=avg[5],
                    mean_redundancy=avg[6],min_shapley=arm.shapley.min(),max_shapley=arm.shapley.max()))
    if len(rows)!=54 or checks!=108:
        raise ValueError("Missing B_38 comparisons")
    return pd.DataFrame(rows),pd.DataFrame(roles),raw,replay,checks


def main(out:Path,threads:int):
    out = Path(out)
    if (threads<1 or base.PRIORS[1]!="chem_site" or base.RIDGE!=0.25 or study.NBUY!=N
            or not np.allclose(PREDECESSOR.sum(axis=0),1.,atol=1.e-12,rtol=0.)):
        raise ValueError("B_38 requires the original eight-pair design")
    ref = _reference()
    data,archive = base.frozen_inputs()
    curves,donors,folds = [],[],[]
    with threadpool_limits(limits=threads):
        for idx,source in enumerate(base.SOURCES):
            frame = data.loc[data.source.eq(source)].reset_index(drop=True)
            menus = base.groups(frame,base.SOURCES[source])
            identity = study.identities(frame,menus)
            gram = base.design_matrix(frame[source_swap.STRUCTURE])
            priors = frame[list(base.PRIORS)].to_numpy(float)
            prior = priors[:,1]
            sim = controls.parent_similarity(frame,menus)
            fixed = []
            for tag,test,pool in study.layouts(idx,source,menus,identity,[]):
                rng = np.random.default_rng([split.SEED,idx,tag["rep"],tag["block"],28])
                plans = study.plans(menus,test,pool,gram,prior,sim,rng)
                orders = {name:plans[name] for name in POLICIES}
                study._checked_orders(menus,test,pool,orders,identity,tag)
                fixed.append((tag,test,orders))
            y = frame.variant_y.to_numpy(float)
            base.verify_cold(menus,y,priors,archive)
            for i,(tag,test,orders) in enumerate(fixed,1):
                for name,order in orders.items():
                    _fold(dict(**tag,policy=name),menus,test,order,gram,prior,y,curves,donors,folds)
                if i%25==0:
                    print(f"B38 {source} {i}/{len(fixed)} folds",flush=True)
            del gram,sim
    curve,role,local,replay,checks = _summaries(curves,donors,ref)
    fold = pd.DataFrame(folds)
    if len(fold)!=600 or fold.duplicated(["target","rep","block","policy"]).any():
        raise ValueError("Missing policy folds")
    curve.to_csv(out/"subset_curves.csv",index=False)
    role.to_csv(out/"subset_roles.csv",index=False)
    fold.to_csv(out/"subset_folds.csv",index=False)
    local.to_csv(out/"subset_slots_local.csv",index=False)
    status = dict(status="OK" if replay==checks else "REVIEW",folds=len(fold)//len(POLICIES),
                  policy_folds=len(fold),subsets_per_order=len(MASK),replay=replay,checks=checks,
                  efficiency_max_abs=float(fold.efficiency_abs.max()))
    split.write(out/"subset_status.json",dict(**status,policies=list(POLICIES),reference_sha256=ARCHIVE,
        code_sha256=split.sha(Path(__file__)),tie_threshold=EPS,
        weights="Weight fold summaries and donor slots by held-out parent count. Layouts reuse parents.",
        value="Mean regret reduction. Negative Shapley values indicate harm averaged over predecessor sets.",
        subset="Uniform among equal-sized subsets of the eight purchases. Fixed observed pool, no reselection.",
        redundancy="Mean squared contrast-kernel cosine to seven others. Grouped by within-order mean.",
        scope="Retrospective diagnostic only. Never use held-out contributions to optimize purchases."))
    print("B_SUBSET_{status} policy_folds={policy_folds} replay={replay}/{checks}".format(**status),flush=True)
    return status
