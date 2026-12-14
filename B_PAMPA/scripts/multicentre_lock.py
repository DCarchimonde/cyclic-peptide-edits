"""B125. Freeze within-paper choices, held-out clusters and structural purchase orders."""
from pathlib import Path
from hashlib import sha256
import json,argparse
from itertools import combinations
import numpy as np
import pandas as pd
from rdkit import Chem,rdBase
from threadpoolctl import threadpool_limits

import external_menus as m
import external_files as files
import design_benchmark as bench
import support_design as base
import panel_allocation as pa
import ring_context_controls as ctrl
import reliability_design as rd
import reference_stability as rs
import query_design as qd
from reference_radius import radius
from source_swap import STRUCTURE

DIR=base.ROOT/'multicentre'
SHER={'2020_Le Roux','2023_LExact','2024_Ly'}
RELATED={'2015_Bockus_2','2020_Hosono'}
POLICIES=['greedy','exchange','leading','radius']
def state(r):
    """Symmetric state kernel, with cyclic indexing even for short rings."""
    mol=Chem.MolFromSmiles(r.parent_smiles)
    site=int(r.parent_n_idx)
    ring,=[z for z in mol.GetRingInfo().AtomRings() if site in z and len(z)>=9]
    j=ring.index(site)
    ring=ring[j:]+ring[:j]
    if mol.GetAtomWithIdx(ring[1]).GetHybridization()!=Chem.HybridizationType.SP3:
        ring=ring[:1]+ring[1:][::-1]
    atoms=[mol.GetAtomWithIdx(i) for i in ring]
    s=['ester' if a.GetAtomicNum()==8 else 'NH' if a.GetTotalNumHs()==1 else
       'N5' if a.IsInRingSize(5) else 'substituted' for a in atoms if a.GetAtomicNum() in (7,8)]
    if s[0]!='NH' or len(s)<4:raise ValueError('Invalid anchor')
    nh=[sum(t=='NH' and min(i,len(s)-i)==k for i,t in enumerate(s)) for k in [3,2,1]]
    return tuple(s[i%len(s)] for i in range(-3,4)),nh

def matrices(f):
    states,nh=zip(*(state(r) for r in f.itertuples()))
    return base.design_matrix(f),ctrl.embedding(states,symmetric=True),np.array(nh,float)

def check_orbits(x):
    """All indistinguishable parent anchors must yield the same two kernels and shells."""
    rows=[]
    for i,r in x.iterrows():
        g=Chem.MolFromSmiles(r.parent_smiles)
        keys={}
        for atom in g.GetAtoms():
            if atom.GetAtomicNum()==7:
                atom.SetAtomMapNum(1)
                keys[atom.GetIdx()]=m.canonical(g)
                atom.SetAtomMapNum(0)
        for alt,root in keys.items():
            if root==keys[int(r.parent_n_idx)]:
                rows.append(dict(**r.drop('parent_n_idx'),parent_n_idx=alt,original=i))
    expanded=pd.DataFrame(rows)
    ix=expanded.original.to_numpy()
    for a,b in zip(matrices(expanded),matrices(x),strict=True):
        np.testing.assert_allclose(a,b[ix] if a.shape[1]==3 else b[np.ix_(ix,ix)],atol=1e-12,rtol=0)
    return expanded[['pair_id','parent_n_idx']]

def qualify(x):
    """Exclude any skeleton shared with the two development groups' companion series."""
    x=x.copy()
    x['cluster']=['Sherbrooke' if s in SHER else s for s in x.source]
    x['flat']=[m.identity(files._keys(s)[3],'flat') for s in x.parent_smiles]
    related=set(x.loc[x.source.isin(RELATED),'flat'])
    x['role']=np.select([~x.complete,x.source.isin(RELATED),x.flat.isin(related)],
                        ['unquantified','shared_authors','shared_skeleton'],'eligible')
    return x

def menus(f):
    return [g.index.to_numpy() for _,g in f.groupby('group_id',sort=False)]

def bank_data():
    """No external endpoints or old forecasts are supplied to the allocator."""
    keys=pd.read_csv(base.ROOT/list(base.ARCHIVE)[1],usecols=['pair_id','model'])
    active=set(keys.loc[keys.model==base.PRIORS[1],'pair_id'])
    cols=STRUCTURE+['source','group_id','parent_id','variant_id','backbone_id','protocol_id','series_id']
    frame=pd.read_csv(m.EDITS,usecols=cols)
    frame=frame.loc[frame.pair_id.isin(active)&frame.source.isin(base.SOURCES)]
    frame=frame.loc[frame.groupby('group_id').pair_id.transform('size')>=2].sort_values(['source','group_id','pair_id'])
    if len(frame)!=2336:raise ValueError('donor set')
    return frame.rename(columns={'backbone_id':'backbone'})

def validate_donor(f,n,k,s,h,alpha):
    """Check against historical parsing, prior to testing new menus."""
    from types import SimpleNamespace
    import ring_context as ring
    df=f.rename(columns={'backbone':'backbone_id'}).assign(variant_y=0.)
    panels=base.groups(df,base.SOURCES[n])
    t=SimpleNamespace(name=n,frame=df,menus=panels,gram=k,mix=(s+k)*.5,other=None)
    old,a=rd.local_alignment(t)
    tokens=[tuple(v[0] for v in ring.context(Chem.MolFromSmiles(r.parent_smiles),int(r.parent_n_idx))) for r in f.itertuples()]
    np.testing.assert_allclose(ctrl.embedding(tokens,symmetric=True),s,atol=1e-12,rtol=0)
    np.testing.assert_array_equal(old,h)
    np.testing.assert_allclose(a['leading'],alpha,atol=1e-10,rtol=0)
    np.testing.assert_allclose(k,base.design_matrix(f),atol=1e-12,rtol=0)
    return bench.held.identities(df,panels)[2]

def radius_order(k,pairs,bb,queries,n=8):
    """Minimize the sum of equal-menu residual radii with quadratic noise."""
    left,right=pairs.T
    q=np.concatenate(queries)
    slots=[np.ix_(v,v) for v in np.split(np.arange(len(q)),np.cumsum(list(map(len,queries)))[:-1])]
    u=k[:,left]-k[:,right]
    r=u[left]-u[right]+base.RIDGE*np.eye(len(left))
    h=u[q]
    z=k[np.ix_(q,q)]
    cache={}
    def value(order):
        t=tuple(sorted(order))
        if t not in cache:
            j=np.array(t,int)
            residual=z-h[:,j]@np.linalg.solve(r[np.ix_(j,j)],h[:,j].T)
            cache[t]=np.mean([radius(residual[slot]) for slot in slots])
        return cache[t]
    def candidates(fixed):
        return np.flatnonzero(~np.isin(bb,bb[fixed]))
    a=[]
    for _ in range(n):
        a.append(min(candidates(a),key=lambda j:round(value(a+[j]),12)))
    for i in range(n):
        def loss(j):
            b=a[:i]+[j]+a[i+1:]
            return sum(value(b[:l]) for l in range(i+1,n+1))
        winner=min(candidates(a[:i]+a[i+1:]),key=loss)
        if loss(winner)<loss(a[i])-1.e-10:a[i]=winner
    return np.asarray(a)

def choices(k,s,h,ref,q,f,allowed=None,plus=False):
    library=menus(ref)
    eligible=[a for j,a in enumerate(library) if len(a)==2 and (allowed is None or allowed[j])]
    pairs=np.stack(eligible)
    labels=f.backbone.to_numpy()[pairs[:,0]]
    left,right=pairs.T
    u=k[:,left]-k[:,right]
    v=qd.contrast_kernel(k,left,right,left,right)
    a,b=rs.determinant(np.arange(len(pairs)),labels,(v,u[left]-u[right]))
    alloc=pa.PanelAllocator(k,s,h,library)
    leading,alpha=alloc.allocate(pairs,labels,q,8)
    plans=dict(greedy=a,exchange=b,leading=leading)
    if plus:plans['radius']=radius_order(k,pairs,labels,q)
    return {name:pairs[order] for name,order in plans.items()},alpha,pairs

def separation(a,b):
    def keys(df):
        return list(zip(*(files._keys(g) for g in sorted(set(df.parent_smiles)|set(df.variant_smiles)))))
    left,right=keys(a),keys(b)
    return {k:len(set(i)&set(j)) for k,i,j in zip(files.KEYS,left,right,strict=True)}

def checked_options(x):
    if len(x)!=x.pair_id.nunique() or not x.complete.all():raise ValueError('unresolved products')
    if x.groupby('flat').cluster.nunique().max()!=1:raise ValueError('connectivity split')
    if x.groupby('group_id').source.nunique().max()!=1:raise ValueError('source split')
    if x.groupby('group_id').variant_smiles.nunique().min()<2:raise ValueError('incomplete query')
    l=x[x.source==m.LEX]
    prior=pd.read_csv(base.ROOT/'transfer_freeze/options.csv',dtype=str)
    assert set(zip(l.parent,l.variant))==set(zip(prior.parent_record,prior.variant_record))
    if len(x[x.source==m.TH])!=6:raise ValueError('Thorpe coverage')
    if set(x[x.source=='2024_Ly'].name)!=set('14c 14d 18c 18d 19c 19d'.split()):raise ValueError('Ly coverage')

def run(out):
    out.mkdir(parents=True,exist_ok=True)
    audit=qualify(m.build())
    audit.drop(columns=['variant_smiles','parent_smiles']).to_csv(out/'inventory.csv',index=False,lineterminator='\n')
    x=audit.loc[audit.role=='eligible'].reset_index(drop=True)
    checked_options(x)
    check_orbits(x).to_csv(out/'anchors.csv',index=False,lineterminator='\n')
    teams=pd.read_csv(DIR/'author_clusters.tsv',sep='\t').set_index('source').author_cluster
    assert x.source.map(teams).nunique()==x.cluster.nunique() and 'UCSC' not in x.source.map(teams).values
    print(x.groupby('cluster').agg({'group_id':'nunique','backbone':'nunique','pair_id':'size'}),flush=True)
    orders=[];records=[];pools=[]
    def save(f,ref,target,arm,held,q,plans,alpha,pairs):
        hits=separation(ref,target)
        if sum(hits.values()):raise ValueError('identity overlap')
        if len(np.intersect1d(pairs,np.concatenate(q))) or set(ref.source)&set(target.source):
            raise ValueError('pool leakage')
        n=ref.loc[pairs[:,0],'backbone'].nunique()
        if n<8:raise ValueError('budget infeasible')
        records.append(dict(arm=arm,held=held,menus=len(q),library_menus=ref.group_id.nunique(),
           eligible_pairs=len(pairs),eligible_backbones=n,alpha=round(alpha,12),**hits))
        for i,j in pairs:
            pools.append(dict(arm=arm,held=held,left=f.pair_id[i],right=f.pair_id[j],backbone=f.backbone[i]))
        for policy,selected in plans.items():
            if len(selected)!=8 or f.loc[selected[:,0],'backbone'].nunique()!=8:raise ValueError('budget')
            for u,(i,j) in enumerate(selected):
                if f.source[i]!=f.source[j] or f.group_id[i]!=f.group_id[j]:raise ValueError('cross-assay pair')
                orders.append(dict(arm=arm,held=held,policy=policy,cost=2*(u+1),
                  source=f.source[i],backbone=f.backbone[i],left=f.pair_id[i],right=f.pair_id[j]))
    k,s,h=matrices(x)
    for held,target in x.groupby('cluster'):
        ref=x[x.cluster!=held]
        q=menus(target)
        save(x,ref,target,'external',held,q,*choices(k,s,h,ref,q,x,plus=True))
    print('External plans complete',flush=True)
    for arm,bank in bank_data().groupby('source'):
        ref=bank.reset_index(drop=True)
        f=pd.concat([ref,x],ignore_index=True)
        target=f.iloc[len(ref):]
        k,s,h=matrices(f)
        z=len(ref)
        alpha=pa.PanelAllocator(k,s,h,menus(ref)).coefficient
        allowed=validate_donor(ref,arm,k[:z,:z],s[:z,:z],h[:z],alpha)
        # One buying decision for all external queries, within the same budget.
        q=menus(target)
        save(f,ref,target,arm,'all',q,*choices(k,s,h,ref,q,f,allowed))
    for name,tab in [('orders',orders),('pools',pools),('instances',records)]:
        pd.DataFrame(tab).to_csv(out/(name+'.csv'),index=False,lineterminator='\n')
    print(pd.DataFrame(records).to_string(index=False),flush=True)
    bench.save(out/'lock.json',{p.name:bench.digest(p) for p in
       [*(out/k for k in ('anchors.csv','orders.csv','inventory.csv','pools.csv','instances.csv')),
        DIR/'protocol.md',DIR/'author_clusters.tsv',Path(__file__),Path(m.__file__),Path(pa.__file__)]})

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--out',type=Path,required=True)
    with threadpool_limits(limits=1),rdBase.BlockLogs():run(ap.parse_args().out)
