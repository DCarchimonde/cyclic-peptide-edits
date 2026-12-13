"""B111. Remove each sublibrary from both sides of the paired decoder comparison."""
import argparse
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import contrast_precision as prec
import coverage_challenge as split
import pool_size as pool
import query_design as query
import reference_stability as stress
import support_design as base


def freeze(idx, menus, layouts, gram):
    """Keep the original fold exclusions. Replenish depleted pools in B105 priority order."""
    bb = pd.factorize(menus.backbone_id, sort=True)[0]
    proto, levels = pd.factorize(menus.protocol_id, sort=True)
    groups = len(levels)
    eligible = np.unique(np.concatenate([s for _, _, s in layouts]))
    a = menus.left.to_numpy()[eligible]
    left = np.zeros((len(menus), len(menus)))
    right = np.zeros_like(left)
    left[np.ix_(eligible, eligible)] = query.contrast_kernel(gram, a, a+1, a, a+1)
    h = gram[:, a] - gram[:, a+1]
    right[np.ix_(eligible, eligible)] = h[a] - h[a+1]
    packed = np.empty((len(layouts), groups+1, pool.REPEATS+1, pool.K), dtype=np.int32)
    registry = sha256()
    for f, (tag, test, candidates) in enumerate(layouts):
        key = [idx, tag['rep'], tag['block']]
        keep = proto[candidates][None, :] != np.arange(-1,groups)[:, None]
        backbones, inv = np.unique(bb[candidates], return_inverse=True)
        possible = np.zeros((groups+1,len(backbones)),bool)
        g, j = np.nonzero(keep)
        possible[g,inv[j]] = True
        allowed = np.empty((*packed.shape[1:3], len(candidates)), bool)
        allowed[:,-1] = keep
        for draw in range(pool.REPEATS):
            order = np.random.default_rng([pool.SEED,0,*key,draw]).permutation(len(backbones))
            take = possible[:,order] & (np.cumsum(possible[:,order],axis=1)<=32)
            if not (take.sum(axis=1)==32).all():
                raise ValueError('Insufficient reference coverage')
            allowed[:,draw] = take[:,np.argsort(order)][:,inv] & keep
        registry.update(allowed.tobytes())
        unique, index = np.unique(allowed.reshape(-1,len(candidates)),axis=0,return_inverse=True)
        selected = np.stack([stress.determinant(candidates[m],bb,(left,right))[1] for m in unique])
        choice = selected[index].reshape(packed[f].shape)
        if (test[choice].any() or (proto[choice[1:]]==np.arange(groups)[:,None,None]).any()
                or (np.diff(np.sort(bb[choice],axis=-1),axis=-1)==0).any()
                or not np.take_along_axis(allowed,np.searchsorted(candidates,choice),axis=2).all()):
            raise ValueError('Invalid or contaminated purchase schedule')
        packed[f] = choice
        if (f+1)%25 == 0:
            print(f'B111 study {idx+1} {f+1}/100 folds scheduled',flush=True)
    return proto, packed, dict(pools=registry.hexdigest(),orders=sha256(packed.astype('<i4').tobytes()).hexdigest())


def score(menus, layouts, kernels, y, packed):
    result = np.zeros((len(menus), *packed.shape[1:3], 2))
    sizes, starts = menus['size'].to_numpy(), menus.left.to_numpy()
    for f, (_, test, _) in enumerate(layouts):
        view = menus.loc[test].reset_index(drop=True).copy()
        view['left'] = np.cumsum(sizes[test])-sizes[test]
        q = np.flatnonzero(np.repeat(test,sizes))
        orders, mapping = np.unique(packed[f].reshape(-1,pool.K),axis=0,return_inverse=True)
        a = starts[orders]
        d = y[a]-y[a+1]
        for j, gram in enumerate(kernels):
            pred = pool.forecasts(gram,q,a,d)
            loss,_ = base.outcomes(y[q],pred.reshape(len(q),-1),view)
            means = loss.reshape(len(view),len(a),8).mean(axis=-1)
            result[test,:,:,j] += means[:,mapping.ravel()].reshape(len(view),*packed.shape[1:3])
    return result/20


def run(out):
    out.mkdir(parents=True,exist_ok=True)
    if any(out.iterdir()) or pool.REPEATS!=16 or base.RIDGE!=.25:
        raise ValueError('Use new output with frozen B108 settings')
    path = base.ROOT/'pool_factorial'/'draws.csv'
    reference = pd.read_csv(path)
    data,_ = base.frozen_inputs()
    split.write(out/'plan.json',dict(
        question='Does the quantitative ring effect stay negative after removing one sublibrary from queries and donors?',
        design='All single omissions with the B108 32-backbone and full pools. Keep layouts and exclusions. Filter and refill by original backbone priorities, then reselect exchange orders.',
        outcomes='Mean over eight budgets and twenty layouts per retained query, then across queries. Report donor and query components separately.',
        criterion='Maximum joint omission contrast below -1e-7 within each study and pool size. No inference from the count of omissions.',
        archive=base.ARCHIVE, seed=pool.SEED, reference_lf=prec.hash_file(path),code_lf=prec.hash_file(Path(__file__))))
    rows, checks, summary, hashes = [], [], [], {}
    for idx,name in enumerate(base.SOURCES):
        frame = data.loc[data.source.eq(name)].reset_index(drop=True)
        menus,_,layouts,kernels = pool.prepare(idx,name,frame)
        proto,orders,hashes[name] = freeze(idx,menus,layouts,kernels[1])
        split.write(out/'schedules.json',hashes)
        values = score(menus,layouts,kernels,frame.variant_y.to_numpy(),orders)
        for size,slots in [('32',slice(0,16)),('full',slice(16,17))]:
            tag = dict(target=name,available=size)
            draws = values[:,0,slots,0].mean(0)-values[:,0,slots,1].mean(0)
            stored = reference[(reference.target==name)&(reference.available==size)].sort_values('draw')
            if len(stored)!=len(draws):
                raise ValueError('Wrong pool draws')
            for i,(actual,old) in enumerate(zip(draws,stored.decoder_exchange,strict=True)):
                checks.append(dict(**tag,draw=i+1,computed=actual,archived=old,absolute_error=abs(actual-old)))
            losses = values[:,:,slots,:].mean(axis=2)
            dif = losses[...,0]-losses[...,1]
            overall = dif[:,0].mean()
            group = []
            for k in range(1,losses.shape[1]):
                keep = proto!=k-1
                query_only = dif[keep,0].mean()
                joint = dif[keep,k].mean()
                donor_only = dif[:,k].mean()
                if abs(joint - query_only - (donor_only-overall)/keep.mean())>1e-11:
                    # Queries in the omitted group could never buy from that group.
                    raise ValueError('Mismatch in paired omission decomposition')
                change = np.any(orders[:,0,slots]!=orders[:,k,slots],axis=-1)
                group.append(dict(**tag,omitted_protocol_index=k-1,retained_parents=int(keep.sum()),
                    schedules_changed=int(change.sum()),schedules_total=change.size,
                    original=losses[keep,k,1].mean(),mixture=losses[keep,k,0].mean(),
                    baseline=overall,query_only=query_only,donor_only=donor_only,joint=joint,
                    query_shift=query_only-overall,reselection_shift=joint-query_only))
            rows.extend(group)
            stats = pd.DataFrame(group)
            summary.append(dict(**tag,baseline=overall,omissions=len(group),lower=int((stats.joint < -1.e-7).sum()),
                minimum=stats.joint.min(),maximum=stats.joint.max(),most_adverse=int(stats.loc[stats.joint.idxmax(),'omitted_protocol_index']),
                max_abs_query=stats.query_shift.abs().max(),max_abs_reselection=stats.reselection_shift.abs().max()))
    if len(checks)!=34 or len(rows)!=110 or max(r['absolute_error'] for r in checks)>1e-10:
        raise ArithmeticError('B108 replay or group count changed')
    for key,items in [('omissions',rows),('summary',summary),('replay',checks)]:
        pd.DataFrame(items).to_csv(out/(key+'.csv'),index=False,lineterminator='\n')
    split.write(out/'status.json',dict(status='OK',replay=len(checks),omissions=len(rows),
        sha256_lf={p.name:prec.hash_file(p) for p in sorted(out.iterdir())}))
    print(pd.DataFrame(summary).to_string(index=False),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--threads',type=int,default=1)
    args=p.parse_args()
    with threadpool_limits(limits=args.threads):
        run(args.out)
