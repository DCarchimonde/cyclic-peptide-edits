"""Full-bank bounds on worst-case regret under a pointwise uniform comparator."""
from pathlib import Path
from argparse import ArgumentParser
from itertools import product
import json
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
from rdkit import rdBase
from recovered_query import recover,primary,L,S

def geometry(k,cross,bank,joint,ids):
    # Work only on the positive eigenspace of the centered action Gram.
    vals,u=np.linalg.eigh((k+k.T)/2)
    keep=vals>1.e-10*vals[-1]
    assert vals[0]>-1.e-10 and keep.any()
    white=u[:,keep]/np.sqrt(vals[keep])
    c=white.T@cross
    p=c@np.linalg.pinv(bank,rcond=1.e-12,hermitian=True)@c.T
    s,v=np.linalg.eigh((p+p.T)/2)
    assert s.min()>-1.e-9 and s.max()<1+1.e-9
    a=(joint@u[:,keep]*np.sqrt(vals[keep]))@v
    r=np.linalg.norm(a,axis=1)
    active=np.flatnonzero(np.abs(r-r.max())<1.e-10)
    farthest=a[active]/r.max()
    assert np.max(np.abs(farthest[:,s>1-1.e-10]),initial=0.)<1.e-9
    energies=(farthest*farthest)@(s/np.maximum(1.-s,1.e-12))
    # Independent constrained minimum-norm solves in the unreduced Gram matrix.
    augmented=np.block([[k,cross],[cross.T,bank]])
    rhs=np.c_[np.zeros((len(active),len(k))),joint[active]@cross/r.max()]
    coef=np.linalg.lstsq(augmented,rhs.T,rcond=1.e-12)[0]
    np.testing.assert_allclose(augmented@coef,rhs.T,atol=1.e-10,rtol=0.)
    direct=np.diag(rhs@coef)
    np.testing.assert_allclose(energies,direct,atol=1.e-10,rtol=0.)
    details=[dict(tuple_index=int(ix),options_at_vertex=' '.join(ids[joint[ix]>0]),
                  tie_energy=en,tie_energy_direct=di) for ix,en,di in zip(active,energies,direct)]
    return details,dict(dimension=int(keep.sum()),actions=len(joint),retained_energy_max=float(s[-1]),
                unmeasured_uniform_risk=r.max(),farthest=len(farthest),
                min_tie_energy=energies.min(),max_tie_energy=energies.max())

def split(data,ref,query,k,arm,label,vertices):
    pairs=np.stack([u for u in L.menus(ref) if len(u)==2])
    left,right=pairs.T
    delta=k[:,left]-k[:,right]
    gram=delta[left]-delta[right]
    assert not np.intersect1d(query.index,pairs.ravel()).size
    def analyse(indices,center,rows,scope,menu):
        sub=k[np.ix_(indices,indices)]
        c=center@delta[indices]
        for ridge in [0.,.25]:
            key=dict(arm=arm,split=label,scope=scope,menu=menu,ridge=ridge)
            detail,summary=geometry(center@sub@center.T,c,gram+ridge*np.eye(len(gram)),rows,
                                    data.loc[indices,'pair_id'].to_numpy())
            vertices.extend(dict(**key,**entry) for entry in detail)
            yield dict(**key,options=len(indices),references=len(pairs),**summary)
    weights=[];all_ids=[]
    for group,table in query.groupby('group_id'):
        g=table.iloc[0]
        team=query[query.cluster==g.cluster]
        source=team[team.source==g.source]
        backbone=source[source.backbone==g.backbone]
        w=1/(query.cluster.nunique()*team.source.nunique()*source.backbone.nunique()*backbone.group_id.nunique())
        idx=table.index.to_numpy()
        weights.append((idx,w));all_ids.extend(idx)
        n=len(idx)
        yield from analyse(idx,np.eye(n)-np.ones((n,n))/n,np.eye(n),'menu',group)
    assert abs(sum(w for _,w in weights)-1)<1.e-10
    n=len(all_ids)
    center=np.eye(n)
    choices=[]
    offset=0
    for idx,w in weights:
        rows=np.arange(offset,offset+len(idx))
        center[np.ix_(rows,rows)]-=1./len(rows)
        choices.append(w*np.eye(n)[rows])
        offset+=len(rows)
    actions=np.array([np.sum(r,axis=0) for r in product(*choices)])
    yield from analyse(np.asarray(all_ids),center,actions,'joint','all')

def study(vertices):
    x=S.check()
    x=x[~x.source.isin(primary.EXCLUDE)].reset_index(drop=True)
    t,_,_=recover()
    data=pd.concat([x,t],ignore_index=True)
    k=L.matrices(data)[0]
    for group,query in x.groupby('cluster'):
        ref=x[x.cluster!=group]
        yield from split(data,ref,query,k,'external',group,vertices)
    yield from split(data,x,data.iloc[len(x):],k,'recovered','Golosov',vertices)
    yr=data.source.str[:4].astype(int)
    first=yr.groupby(data.cluster).transform('min')
    for cutoff in [2020,2021,2023]:
        yield from split(data,data[yr<=cutoff],data[first>cutoff],k,'calendar',str(cutoff),vertices)

def test_cap():
    # Dense independent check using the two possible endpoint regrets.
    max_error=0.; cases=0
    for angle in np.linspace(0,np.pi/2,81):
        e=np.sin(angle); d=np.cos(angle)
        for eta in [0,.01,.15,.3,.5,.75,1.]:
            x=np.linspace(0,1.,20001)
            x=np.r_[x,d*(1.-1.e-10),max(d-1.e-12,0),e*(1.-1.e-10)]
            m=x*e; w=np.sqrt(np.maximum(1.-x*x,0.))*d
            t=np.where(m>=w,1.,np.minimum(eta,m/np.maximum(w,1.e-30)))
            worst=np.maximum((1.-t)*(w+m),(1.+t)*(w-m)).max()
            exact=max(d,(1.-eta)*(1. if e<=d else 2*e*d))
            max_error=max(max_error,abs(worst-exact));cases+=1
    assert max_error<2.e-6
    return dict(cases=cases,max_error=max_error)

def main(out):
    out.mkdir(exist_ok=True,parents=True)
    details=[]
    df=pd.DataFrame(study(details))
    farthest=pd.DataFrame(details)
    farthest.to_csv(out/'uniform_vertices.csv',index=False,float_format='%.13g')
    assert df.farthest.sum()==len(farthest)
    df.to_csv(out/'uniform_geometry.csv',index=False,float_format='%.12g')
    records=[]
    for (arm,ridge),t in df.groupby(['arm','ridge']):
        menu=t[t.scope=='menu'];binary=menu[menu.options==2];joint=t[t.scope=='joint']
        records.append(dict(arm=arm,ridge=float(ridge),menus=len(menu),binary=len(binary),joint=len(joint),
                            binary_max=binary.retained_energy_max.max(),menu_max=menu.retained_energy_max.max(),
                            joint_max=joint.retained_energy_max.max(),joint_tie_max=joint.max_tie_energy.max()))
    info=dict(bounds=records,binary_cap_check=test_cap(),checked_vertices=len(farthest),
              vertex_max_discrepancy=float((farthest.tie_energy-farthest.tie_energy_direct).abs().max()))
    print(json.dumps(info,indent=2))
    (out/'uniform_geometry.json').write_text(json.dumps(info,indent=2)+'\n',encoding='utf-8')

if __name__=='__main__':
    arg=ArgumentParser()
    arg.add_argument('--out',type=Path,required=True)
    with rdBase.BlockLogs(),threadpool_limits(1):
        main(arg.parse_args().out)
