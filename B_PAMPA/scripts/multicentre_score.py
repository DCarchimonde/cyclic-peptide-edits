"""B126. Evaluate all B125 locked decisions and verify against direct linear solves."""
import argparse,json,io
from pathlib import Path
from xml.etree import ElementTree as ET
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
from rdkit import rdBase
import external_menus as m
import multicentre_lock as L
from multicentre_lock import DIR,base,pa,bench
from pool_size import forecasts

COMMIT='dc26f9f432f3789bd9ef93385bafed2b257f621d'
PIN='9d8129fbc534ed284bf68debc118fe37b8573f5f46419f42e719b7e830735d3d'
XML=m.ROOT/'cache/PMC11348715.1.xml'
XML_HASH='4c238c2059e8735fc5ecdb0b0e37b9da589ebdea6be7b2731d2183e5c6d2d350'
SEED=20261214125
N=512
LOCK=DIR/'lock'
METRIC=['regret','hit']
C=['arm','policy']
U=['cluster','source','backbone','group_id']
def check():
    if bench.digest(LOCK/'lock.json')!=PIN:raise ValueError('Changed lock')
    for filename,pin in json.loads((LOCK/'lock.json').read_bytes()).items():
        path=next(p/filename for p in (LOCK,DIR,m.ROOT/'scripts') if (p/filename).is_file())
        if bench.digest(path)!=pin:raise ValueError(filename)
    z=L.qualify(m.build())
    pd.testing.assert_frame_equal(z.drop(columns=['parent_smiles','variant_smiles']).astype(str),
        pd.read_csv(LOCK/'inventory.csv',keep_default_na=False,dtype=str))
    return z.loc[z.role=='eligible'].reset_index(drop=True)

def observed(x):
    if m.sha(XML)!=XML_HASH:raise ValueError('Wrong Thorpe table')
    a=[[''.join(c.itertext()).strip() for c in row] for row in ET.parse(XML).findall('.//table-wrap[@id="tab1"]//tr')]
    if ''.join(a[0][5].split())!='logPapp':raise ValueError('Thorpe header')
    t={r[0].split()[0]:float(r[5].split()[0].replace('−','-')) for r in a[1:] if '±' in r[5]}
    z=pd.read_csv(m.SWE,dtype=str)
    for r in z[z.ID.isin(['MC-4666','MC-4667','MC-4668'])].itertuples():
        assert t[r.Original_ID]==float(r.Standardized_Value)
    old=pd.read_csv(io.BytesIO(m.npmmp._download()[0]),dtype=str)
    old.index+=1
    wang=pd.read_csv(m.ROOT/'configs/wang2015_pampa.csv').set_index('source_compound')
    ly=pd.read_csv(m.LY).set_index('Compound #')
    ids=set(zip(x.source,x.variant))
    raw={}
    for line in m.RAW.open(encoding='utf8'):
        r=json.loads(line)['row']
        key=(r['Source'],str(r['ID']))
        if key in ids:raw[key]=float(r['PAMPA'])
    def single(r):
        if r.source==m.TH:return t[r.variant]
        if r.source==m.LEX:
            row=old.loc[int(r.variant)]
            assert row.Original_ID==r.name and row.Standardized_Endpoint.strip()=='Log Peff'
            assert float(row.Standardized_Value)==-float(row.Value.split('±')[0])
            return float(row.Standardized_Value)
        if r.source=='2015_Wang':
            w=wang.loc[r.name]
            assert w.observation=='quantified' and w.mean_recovery_lt50pct_reported==0
            return float(w.pampa_log10_cm_s)
        if r.source=='2024_Ly':return -float(ly.loc[r.name,'PAMPA -LogPe'].split('+')[0])
        return raw[r.source,r.variant]
    values=np.array([single(r) for r in x.itertuples()])
    if not (np.isfinite(values).all() and np.all(values<0)):raise ValueError('Endpoint sign')
    return values

def reduce(df,c=C):
    tmp=df.groupby(c+U,as_index=False)[METRIC].mean()
    for n in [3,2,1]:
        tmp=tmp.groupby(c+U[:n],as_index=False)[METRIC].mean()
    return tmp

def audit(df):
    g=reduce(df)
    parts=[]
    def summarise(key,z):
        parts.append(z.groupby(C,as_index=False)[METRIC].mean().assign(population=key))
    summarise('primary',g)
    summarise('equal_menu',df)
    summarise('observed_parent',reduce(df[df.observed_parent]))
    for cluster in sorted(g.cluster.unique()):
        summarise('without_'+cluster,g[g.cluster!=cluster])
    return g,pd.concat(parts,ignore_index=True)

def score(x,y,out):
    out.mkdir(parents=True,exist_ok=True)
    pools=pd.read_csv(LOCK/'pools.csv')
    schedules=pd.read_csv(LOCK/'orders.csv')
    rng=np.random.default_rng(SEED)
    results=[]
    def record(arm,policy,target,cost,p,truth):
        assert p.shape==truth.shape==(len(target),)
        for gid,g in target.assign(prob=p,y=truth).groupby('group_id'):
            assert abs(g.prob.sum()-1.)<1.e-10
            gap=g.y.max()-g.y
            meta={k:g.iloc[0][k] for k in U}
            results.append(dict(**meta,observed_parent=bool(g.iloc[0].parent),options=len(g),
                arm=arm,policy=policy,cost=cost,regret=g.prob@gap,hit=g.prob@(gap<=1e-7)))
    def probs(z,target):
        a=np.zeros(len(z))
        for ix in L.menus(target.reset_index(drop=True)):
            win=np.abs(z[ix]-z[ix].max(axis=0))<=1e-7
            a[ix]=(win/win.sum(axis=0)).mean(axis=1)
        return a
    bank=L.bank_data()
    donors=pd.read_csv(m.EDITS,usecols=['source','pair_id','variant_y'])
    donors=donors[donors.source.isin(base.SOURCES)].set_index('pair_id',verify_integrity=True)
    K=base.design_matrix(x)
    for job in pd.read_csv(LOCK/'instances.csv').itertuples():
        label=job.arm
        if label=='external':
            f=x
            gram=K
            truth=y
            target=x[x.cluster==job.held]
        else:
            ref=bank[bank.source==label]
            f=pd.concat([ref,x],ignore_index=True)
            target=f.iloc[len(ref):]
            truth=np.r_[donors.loc[ref.pair_id,'variant_y'].values,y]
            gram=base.design_matrix(f)
            np.testing.assert_allclose(gram[-len(x):,-len(x):],K,atol=1.e-12,rtol=0)
        q=target.index.to_numpy()
        pos=pd.Series(f.index,index=f.pair_id)
        def view(a):
            return a[(a.arm==label)&(a.held==job.held)]
        pool=view(pools)
        plans=view(schedules)
        names=list(plans.policy.unique())
        orders=[plans[plans.policy==nm].sort_values('cost').left.to_numpy() for nm in names]
        order_ids=[]
        for _ in range(N):
            ix=rng.permutation(len(pool))
            first=np.unique(pool.backbone.to_numpy()[ix],return_index=True)[1]
            order_ids.append(pool.left.to_numpy()[ix[np.sort(first)[:8]]])
        left=pos.loc[np.stack(orders+order_ids).ravel()].to_numpy().reshape(-1,8)
        assert np.array_equal(pos.loc[pool.left].to_numpy()+1,pos.loc[pool.right].to_numpy())
        assert np.array_equal(pos.loc[plans.left].to_numpy()+1,pos.loc[plans.right].to_numpy())
        assert not np.intersect1d(q,np.r_[left.ravel(),left.ravel()+1]).size
        delta=truth[left]-truth[left+1]
        z=forecasts(gram,q,left,delta)
        if not np.isfinite(z).all():raise ValueError('Decode')
        for t in range(8):
            for i,nm in enumerate(names):
                j=left[i,:t+1]
                check_z=pa.decode(gram,np.c_[j,j+1],delta[i,:t+1],q)
                np.testing.assert_allclose(check_z,z[:,i,t],atol=1e-10,rtol=0)
                record(label,nm,target,2*(t+1),probs(check_z[:,None],target),truth[q])
            record(label,'random',target,2*(t+1),probs(z[:,len(names):,t],target),truth[q])
            record(label,'uniform',target,2*(t+1),probs(np.zeros((len(q),1)),target),truth[q])
    aux=DIR/'exact'
    if bench.digest(aux/'manifest.json')!='4b76fd8b4a11f886efa480e157907635a100c7826d99f39a7aeaf1111bf8c258':
        raise ValueError('exact lock changed')
    if json.loads((aux/'manifest.json').read_bytes())['sets.csv']!=bench.digest(aux/'sets.csv'):
        raise ValueError('alternate choices')
    pos=pd.Series(x.index,index=x.pair_id)
    for (held,mode,nm,cost),p in pd.read_csv(aux/'sets.csv').groupby(['held','restrict','policy','cost']):
        ij=np.column_stack([pos.loc[p[col]].values for col in ['left','right']])
        assert (ij[:,1]==ij[:,0]+1).all() and x.loc[ij[:,0],mode].nunique()==cost//2
        target=x.loc[x.cluster==held]
        q=target.index.to_numpy()
        if np.intersect1d(q,ij).size:raise ValueError('overlap')
        z=pa.decode(K,ij,y[ij[:,0]]-y[ij[:,1]],q)
        record('external' if mode=='backbone' else 'flat',nm,target,cost,probs(z[:,None],target),y[q])
    df=pd.DataFrame(results)
    assert not df.duplicated(C+U+['cost']).any()
    assert df.groupby(C).size().eq(24*8).all()
    g,pop=audit(df)
    by=reduce(df,c=C+['cost']).groupby(C+['cost'],as_index=False)[METRIC].mean()
    for arm in ['external','flat']:
        tmp=df[df.arm==arm].pivot(index=U+['cost'],columns='policy',values='regret')
        for v,w in [('greedy','exchange'),('greedy','D_nested'),('leading','leading_exact')]:
            np.testing.assert_allclose(tmp[v],tmp[w],atol=1e-10,rtol=0)
    for name,tab in [('panels',df),('clusters',g),('estimates',pop),('budgets',by)]:
        tab.to_csv(out/(name+'.csv'),index=False,lineterminator='\n',float_format='%.12g')
    bench.save(out/'run.json',dict(schedule_commit=COMMIT,protocol_hash=PIN,random_seed=SEED,
        random_orders_per_instance=N,rdkit=rdBase.rdkitVersion,numpy=np.__version__,pandas=pd.__version__,
        code=bench.digest(__file__),outputs={name:bench.digest(out/name) for name in
        ['panels.csv','clusters.csv','estimates.csv','budgets.csv']}))
    print(pop.loc[pop.population=='primary'].to_string(index=False))

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--out',required=True,type=Path)
    args=a.parse_args()
    with threadpool_limits(limits=1),rdBase.BlockLogs():
        x=check()
        score(x,observed(x),args.out)
