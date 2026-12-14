"""Post hoc sensitivity analysis of structural overlap and component dependence."""
import argparse
from decimal import Decimal
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from threadpoolctl import threadpool_limits

from verify_macro import D, FITS, table, panel_stats, DEFAULT

SEED = 20261214
BOOT = 20000


def describe(smiles):
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2,includeChirality=True,fpSize=2048)
    exact, generic, bits, counts = [], [], [], []
    for s in smiles:
        m = Chem.MolFromSmiles(s)
        sc = MurckoScaffold.GetScaffoldForMol(m)
        exact.append(Chem.MolToSmiles(sc,isomericSmiles=False))
        generic.append(Chem.MolToSmiles(MurckoScaffold.MakeScaffoldGeneric(sc),isomericSmiles=False))
        bits.append(gen.GetFingerprint(m))
        counts.append(gen.GetSparseCountFingerprint(m))
    assert all(exact) and all(generic)
    return dict(typed=np.array(exact),generic=np.array(generic),bits=bits,counts=counts)


def resample(group_index, scaffolds):
    # Connect two formula menus whenever they contain the same scaffold.
    indices = (group_index,pd.factorize(scaffolds)[0])
    X = csr_matrix((np.ones(len(group_index)),indices))
    k, block = connected_components(X@X.T,directed=False)
    sizes = np.bincount(block)
    assert sizes.sum()==239 and k>=2
    rng = np.random.default_rng(SEED)
    draws = rng.integers(0,k,(BOOT,k))
    def stats(d):
        # Same multiplicity for all members. Preserve the mean per menu.
        sums = np.bincount(block,weights=d)
        mean_draw = sums[draws].sum(axis=1)/sizes[draws].sum(axis=1)
        lo, hi = np.quantile(mean_draw,[.025,.975])
        leave = (sum(d)-sums)/(len(d)-sizes)
        return dict(components=k, largest=int(max(sizes)),
                    control_minus_integrated=d.mean(),q025=lo,q975=hi,
                    omit_one_low=min(leave),omit_one_high=max(leave),
                    components_positive=int((sums>1e-12).sum()),
                    components_negative=int((sums< -1e-12).sum()))
    return stats


def run(base,src,inputs,out):
    sys.path.append(str(base/'scripts'))
    from multicentre_lock import bank_data
    frozen=base/'results/closure/macro'
    info=json.loads((frozen/'inventory.json').read_text())
    assert hashlib.sha256(src.read_bytes()).hexdigest()==info['source_sha256']
    for tag in ('metadata','singles'):
        data=(inputs/(tag+'.csv')).read_bytes().replace(b'\r\n',b'\n')
        assert hashlib.sha256(data).hexdigest()==info[tag]
    q=pd.read_csv(inputs/'metadata.csv')
    single=pd.read_csv(inputs/'singles.csv')
    history=bank_data()
    assert set(q.pair_id).isdisjoint(set(single.pair_id)|set(history.pair_id))
    assert set(q.group_id).isdisjoint(set(single.group_id)|set(history.group_id))
    prior=pd.read_csv(frozen/'prior.csv')
    assert prior[['pair_id','group_id']].equals(q[['pair_id','group_id']])
    group_index=pd.factorize(q.group_id)[0]
    menus=[g.index.to_list() for _,g in q.groupby('group_id',sort=False)]
    assert len(q)==693 and len(menus)==239 and len(single)==506 and len(history)==2336
    desc=describe(q.variant_smiles)
    parts=('typed','generic')
    samplers={s:resample(group_index,desc[s]) for s in parts}
    # Fixed plans only. Scores are accessed after all groups and blocks are defined.
    read=table(src)
    y=[int(D*Decimal(read[int(i[1:])-1]['logPeff'])) for i in q.pair_id]
    plans=table(frozen/'plans.csv')
    paired=pd.read_csv(frozen/'scored'/'paired.csv')
    components=[]; summary=[]; split=[]
    for fit,frame in zip(FITS,[history,single]):
        train=describe(frame.variant_smiles)
        sim=np.array([DataStructs.BulkTanimotoSimilarity(b,train['bits']) for b in desc['bits']])
        nn=sim.max(axis=1)
        matches=np.argwhere(sim==1.)
        count_equal=sum(DataStructs.TanimotoSimilarity(desc['counts'][j],train['counts'][k])==1.
                        for j,k in matches)
        w=[int(2*v) for v in prior[fit+'_p']]
        def regrets(chosen):
            return np.array([panel_stats(g,chosen,y,w,0)[0]/(2*D) for g in menus])
        loss={(0,'prior'):regrets(set())}
        chosen={}
        for p in plans:
            if p['fit']!=fit: continue
            ids=p['bought'].split()
            k=(int(p['cap']),p['method'])
            chosen[k]=set(q.index[q.pair_id.isin(ids)])
            loss[k]=regrets(chosen[k])
        for part in parts:
            overlap=np.isin(desc[part],train[part])
            touched=np.array([overlap[m].any() for m in menus])
            summary.append(dict(fit=fit,scaffold=part,train_rows=len(frame),
                n_train=len(set(train[part])),n_test=len(set(desc[part])),
                common=len(set(desc[part])&set(train[part])),
                test_rows_shared=int(sum(overlap)),menus_shared=int(sum(touched)),
                test_nn_median=np.median(nn),test_nn_q90=np.quantile(nn,.9),test_nn_max=max(nn),
                test_nn_ge_070=int(sum(nn>=.7)),test_nn_ge_090=int(sum(nn>=.9)),
                bit_identical_pairs=len(matches),also_count_identical=int(count_equal)))
            for cap in (69,172,173,346,519,693):
                for method in ('prior','bound','coverage','exposure','independent','margin'):
                    d=loss[0 if method=='prior' else cap,method]-loss[cap,'integrated']
                    v=paired[(paired.fit==fit)&(paired.cap==cap)&(paired.control==method)]
                    assert abs(v.control_minus_integrated.item()-d.mean())<1e-12
                    components.append(dict(fit=fit,scaffold=part,cap=cap,control=method,
                                           **samplers[part](d)))
            for name,mask in [('shared',touched),('disjoint',~touched)]:
                if not mask.any():continue
                for k,val in loss.items():
                    if k[0] not in (0,172,173):continue
                    use=chosen.get(k,set())
                    split.append(dict(fit=fit,scaffold=part,scope=name,cap=k[0],method=k[1],
                        menus=int(mask.sum()),reads=sum(int(mask[group_index[i]]) for i in use),
                        regret=val[mask].mean(),gain=(loss[0,'prior']-val)[mask].mean()))
    out.mkdir(parents=True,exist_ok=True)
    for key,result in [('components',components),('overlap',summary),('strata',split)]:
        pd.DataFrame(result).to_csv(out/(key+'.csv'),index=False,float_format='%.13g',lineterminator='\n')
    print(dict(rdkit=rdBase.rdkitVersion,seed=SEED,resamples=BOOT,paired_checks=len(components)))


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions.')
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--base',type=Path,default=DEFAULT)
    a.add_argument('--inputs',type=Path,required=True)
    a.add_argument('--csv',type=Path)
    a.add_argument('--out',type=Path,required=True)
    args=a.parse_args()
    with threadpool_limits(1):
        run(args.base,args.csv or args.base/'cache/jm1c02090_si_001.csv',args.inputs,args.out)
