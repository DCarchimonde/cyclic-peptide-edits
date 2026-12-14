"""Transfer of reference panels. The lock stage accepts structural metadata only."""
import argparse
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem.rdFingerprintGenerator import GetMorganGenerator
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
from threadpoolctl import threadpool_limits
from reviewed_external import EXCLUDE, L, S, pa

RADII=(2,3)
MODES=('greedy','exchange','leading')
TOL=1.e-7


def sha(path):
    return hashlib.sha256(path.read_bytes().replace(b'\r\n',b'\n')).hexdigest()


def save(frame,path):
    frame.to_csv(path,index=False,float_format='%.13g',lineterminator='\n')


def bank():
    f=S.check()
    f=f[~f.source.isin(EXCLUDE)].reset_index(drop=True)
    assert f.cluster.nunique()==8 and f.group_id.nunique()==23
    f=f[f.groupby('group_id').pair_id.transform('size')==2].reset_index(drop=True)
    assert len(f)==38 and f.backbone.nunique()==15 and f.pair_id.is_unique
    return f


def queries(path):
    cols=['source','group_id','pair_id','variant_smiles']
    q=pd.read_csv(path,dtype=str,keep_default_na=False)
    if set(q.columns)!=set(cols) or q.eq('').any().any():raise ValueError('structural manifest only')
    assert len(q)>0 and q.pair_id.is_unique
    q=q.sort_values(['source','group_id','pair_id'],ignore_index=True)
    for _,z in q.groupby(['source','group_id']):
        structures=[Chem.MolFromSmiles(v) for v in z.variant_smiles]
        assert 2<=len(z)<=12 and len({CalcMolFormula(g) for g in structures})==1
        assert len({Chem.MolToSmiles(g) for g in structures})==len(z)
    return q


def kernel(f,radius):
    gen=GetMorganGenerator(radius=radius,fpSize=2048,includeChirality=True)
    fp=[gen.GetFingerprint(Chem.MolFromSmiles(v)) for v in f.variant_smiles]
    k=np.array([DataStructs.BulkTanimotoSimilarity(x,fp) for x in fp])
    bits=np.array([list(x) for x in fp],float)
    counts=bits.sum(axis=1)
    overlap=bits@bits.T
    np.testing.assert_allclose(k,overlap/(counts[:,None]+counts[None,:]-overlap),rtol=0,atol=1.e-13)
    return k


def plans(ref,q):
    assert not (set(ref.source)&set(q.source) or set(ref.pair_id)&set(q.pair_id))
    audit=L.separation(ref,q.assign(parent_smiles=q.variant_smiles))
    if any(audit.values()):raise ValueError('structural overlap '+str(audit))
    records=[]
    summary=[]
    for src,z in q.groupby('source'):
        f=pd.concat([ref,z],ignore_index=True)
        target=f.iloc[len(ref):]
        menus=L.menus(target)
        for radius in RADII:
            k=kernel(f,radius)
            selected,alpha,pairs=L.choices(k,k,np.zeros((len(f),1)),ref,menus,f)
            assert alpha==0 and len(pairs)==19 and set(selected)==set(MODES)
            for name,order in selected.items():
                assert len(order)==8 and ref.loc[order[:,0],'backbone'].nunique()==8
                for t,(i,j) in enumerate(order,1):
                    assert ref.group_id[i]==ref.group_id[j]
                    records.append(dict(source=src,radius=radius,policy=name,pairs=t,cost=2*t,
                        distinct_products=ref.variant_smiles.iloc[order[:t].ravel()].nunique(),
                        donor=ref.source[i],backbone=ref.backbone[i],left=ref.pair_id[i],right=ref.pair_id[j]))
            def same(a,b):
                return sum(int(set(selected[a][:t,0])==set(selected[b][:t,0])) for t in range(1,9))
            summary.append(dict(source=src,radius=radius,menus=len(menus),options=len(z),
                       same_prefix_leading_greedy=same('leading','greedy'),
                       same_prefix_leading_exchange=same('leading','exchange'),
                       same_prefix_greedy_exchange=same('greedy','exchange')))
    return pd.DataFrame(records),dict(overlap=audit,reference_pairs=19,reference_backbones=15,
           pooled_product_count=ref.variant_smiles.nunique(),source_plans=summary)


def lock(ref,q,path,out):
    orders,review=plans(ref,q)
    out.mkdir(exist_ok=True,parents=True)
    save(orders,out/'orders.csv')
    review.update(manifest_sha256=sha(path),orders_sha256=sha(out/'orders.csv'))
    (out/'lock.json').write_text(json.dumps(review,indent=2)+'\n')
    print(json.dumps(review,indent=2))


def predictions(ref,q,orders):
    # Read only the already archived reference measurements at this step.
    y=S.observed(ref)
    idx={v:i for i,v in enumerate(ref.pair_id)}
    for src,z in q.groupby('source'):
        f=pd.concat([ref,z],ignore_index=True)
        ix=f.index[len(ref):].to_numpy()
        for r in RADII:
            k=kernel(f,r)
            tests=[('uniform',np.empty((0,2),int)),('pooled',np.stack(L.menus(ref)))]
            for name in MODES:
                w=orders[(orders.source==src)&(orders.radius==r)&(orders.policy==name)]
                assert list(w.pairs)==list(range(1,9))
                v=np.array([[idx[a],idx[b]] for a,b in zip(w.left,w.right,strict=True)])
                tests.extend((name,v[:end]) for end in range(1,9))
            for name,panel in tests:
                if len(panel):
                    i,j=panel.T
                    pred=pa.decode(k,panel,y[i]-y[j],ix,ridge=.25)
                    c=np.eye(len(k))[i]-np.eye(len(k))[j]
                    w=np.linalg.lstsq(c@k@c.T+.25*np.eye(len(panel)),y[i]-y[j],rcond=None)[0]
                    np.testing.assert_allclose(pred,k[ix]@c.T@w,atol=1.e-11,rtol=0)
                else:pred=np.zeros(len(z))
                yield src,z.reset_index(drop=True),r,name,len(panel),pred


def score(ref,q,path,out,labels):
    review=json.loads((out/'lock.json').read_text())
    assert sha(path)==review['manifest_sha256'] and sha(out/'orders.csv')==review['orders_sha256']
    orders=pd.read_csv(out/'orders.csv',dtype={'source':str})
    planned,info=plans(ref,q)
    pd.testing.assert_frame_equal(planned,orders)
    assert all(review[k]==v for k,v in info.items())
    # All forecasts and order checks finish before opening the target outcome file.
    frozen=list(predictions(ref,q,orders))
    obs=pd.read_csv(labels,dtype={'pair_id':str}).set_index('pair_id',verify_integrity=True)
    assert set(obs.index)==set(q.pair_id) and np.isfinite(obs.y).all()
    rows=[]
    for src,z,r,name,n,pred in frozen:
        truth=obs.y.loc[z.pair_id].values
        for gid,group in z.groupby('group_id'):
            a=group.index
            winners=pred[a].max()-pred[a]<=TOL
            gaps=truth[a].max()-truth[a]
            rows.append((src,gid,r,name,n,2*n,gaps[winners].mean(),(gaps[winners]<=TOL).mean(),
                         int(winners.sum()),' '.join(sorted(group.pair_id.values[winners]))))
    key=['radius','policy','pairs','cost']
    metrics=['regret','hit']
    m=pd.DataFrame(rows,columns=['source','group_id',*key,*metrics,'top_count','top_ids'])
    source=m.groupby(['source',*key],as_index=False)[metrics].mean()
    overall=source.groupby(key,as_index=False)[metrics].mean()
    each=source[source.policy.isin(MODES)].groupby(['source','radius','policy'],as_index=False)[metrics].mean()
    prefixes=each.groupby(['radius','policy'],as_index=False)[metrics].mean()
    for name,table in [('menus',m),('sources',source),('estimates',overall),('source_prefixes',each),('prefixes',prefixes)]:
        save(table,out/(name+'.csv'))
    (out/'outcomes.sha256').write_text(sha(labels)+'\n')
    print(prefixes.to_string(index=False))
    print(overall[overall.pairs.isin([0,8,19])].to_string(index=False))


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--stage',required=True,choices=['lock','score'])
    a.add_argument('--metadata',required=True,type=Path)
    a.add_argument('--out',required=True,type=Path)
    a.add_argument('--outcomes',type=Path)
    args=a.parse_args()
    if not __debug__:raise RuntimeError('enable assertions')
    if (args.stage=='score')!=(args.outcomes is not None):a.error('provide outcomes only when scoring')
    with rdBase.BlockLogs(),threadpool_limits(1):
        f=bank()
        q=queries(args.metadata)
        if args.stage=='lock':lock(f,q,args.metadata,args.out)
        else:score(f,q,args.metadata,args.out,args.outcomes)
