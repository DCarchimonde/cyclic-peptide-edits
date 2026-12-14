"""Independent replay of forecasts and finite signed deviations. No confidence model is assumed."""
from itertools import product
from argparse import ArgumentParser
from pathlib import Path
import numpy as np
import pandas as pd
from replay import P,X,T,Y,N,grids,save

U=pd.read_csv(P/'dispersion.csv',dtype={'variant':str}).set_index(['source','variant'])
assert U.index.is_unique
def limits(mode):
    x=U.raw_center+mode*U.raw_scale
    ok=U.unit=='micro'
    x=x.copy()
    x.loc[ok]=np.log10(x[ok])-6
    return x
U['L']=limits(-1)
U['C']=limits(0)
U['H']=limits(1)
Z=X.join(U,on=['source','variant'])
assert (Z.log10-Z.C).abs().max()<=.08+1e-12 and len(Z)==52
for a in ['L','C','H']:Z[a]=Z[a].fillna(Z.log10)
F=pd.read_csv(P/'all_predictions.csv').set_index('pair_id').loc[X.pair_id]
MU=F.kernel_counts.to_numpy()
assert np.isfinite(MU).all()
def scores(t,s):
    eq=s>=s.max(axis=0)-1.e-7
    prob=eq/eq.sum(axis=0)
    gap=t.max(axis=0)-t
    return np.stack([(gap*prob).sum(axis=0),((gap<=1.e-7)*prob).sum(axis=0)])

def point(ver,base,ys,tag):
    out=[]
    vals={}
    for team,p,b,g,idx,M,w in base:
        t=ys[idx]
        tests={name:v[idx,None] for name,v in zip(F.columns,F.to_numpy().T)}
        tests['NH_plus_agreement']=MU[idx,None]+M@(ys-MU[:,None])
        tests['flat_plus_agreement']=M@ys
        for f,v in tests.items():
            h=scores(t,v)
            k=(team,p,f)
            vals[k]=vals.get(k,0.)+h*w*8
    for (team,p,f),v in vals.items():
        for i,m in enumerate(tag):out.append((ver,m,team,f,*v[:,i]))
    return out

def shift_cases(ver,base):
    view=Z[(Z[ver]==1)&Z.kind.notna()].copy()
    products=view.drop_duplicates('product')
    cases=[];meta=[]
    for src,g in products.groupby('source'):
        active=g[g.raw_scale>0]
        for signs in product([-1,1],repeat=len(active)):
            v=Z.C.to_numpy(copy=True)
            for ix,sign in zip(active.index,signs):
                mask=Z['product'].to_numpy()==Z.at[ix,'product']
                v[mask]=Z.at[ix,'H' if sign>0 else 'L']
            meta.append((src,g.kind.iloc[0],','.join(active.variant),''.join('+' if i>0 else '-' for i in signs)))
            cases.append(v)
    y=np.array(cases).T
    totals={}
    for team,p,b,g,idx,M,w in base:
        reg=scores(y[idx],M@y)[0]
        totals[p]=totals.get(p,0.)+w*reg
        if p=='leading':
            for name,hat in [('NH',MU[idx,None]),('NH_plus_agreement',MU[idx,None]+M@(y-MU[:,None]))]:
                totals[name]=totals.get(name,0.)+w*scores(y[idx],hat)[0]
    df=pd.DataFrame(meta,columns='source kind ordered_ids sign'.split()).assign(pool=ver,**totals)
    df['gain_vs_better_D']=df[['greedy','exchange']].min(axis=1)-df.leading
    df['gain_vs_worse_D']=df[['greedy','exchange']].max(axis=1)-df.leading
    df['NH_gain_from_reference']=df.NH-df.NH_plus_agreement
    return df

def main(out):
    out.mkdir(exist_ok=True,parents=True)
    bounds=[]; records=[]; all_cases=[]
    for ver in ['archive','drop_mixed','drop_Ly']:
        data=Z[Z[ver]==1]
        a=Y.copy()
        a[N]=-T.S3_mean
        full=list(grids(ver,['leading','greedy','exchange']))
        lead=[r for r in full if r[1]=='leading']
        records.extend(point(ver,lead,np.stack([Y,a,Z.C.to_numpy()],axis=1),['CSV','S3','print_center']))
        for group,g in data.groupby('group_id',sort=False):
            row=g.iloc[0]
            champion=g.loc[g.C.idxmax()]
            runner=g[g.index!=champion.name]
            measurable=g.kind.notna().all()
            margin=champion.L-runner.H.max() if measurable else np.nan
            state='unavailable' if not measurable else ('stable' if margin>1e-10 else 'touch' if margin>=-1e-10 else 'reversible')
            bounds.append((ver,row.source,group,champion.variant,champion.C-runner.C.max(),row.kind,measurable,margin,state))
        all_cases.append(shift_cases(ver,full))
    p=pd.DataFrame(records,columns='pool center team forecast regret hit'.split())
    save(p,out/'priors_by_team.csv')
    p=p.groupby(['pool','center','forecast'],as_index=False)[['regret','hit']].mean()
    for name,ref in [('kernel_counts',.0393553240741),('NH_plus_agreement',.0473133680556),('flat_plus_agreement',.080625),('trees',.0754166666666667)]:
        x=p.query("pool=='archive' and center=='CSV' and forecast==@name").regret.item()
        assert abs(ref-x)<1e-11,(name,ref,x)
    save(p,out/'priors.csv')
    b=pd.DataFrame(bounds,columns='pool source group_id leader margin kind recorded lower_margin status'.split())
    save(b,out/'source_intervals.csv')
    cases=pd.concat(all_cases,ignore_index=True)
    save(cases,out/'corners.csv')
    groups=cases.groupby(['pool','source','kind'],as_index=False).agg(
        corners=('leading','size'),worst_gain=('gain_vs_better_D','min'),best_gain=('gain_vs_better_D','max'),
        wins_both=('gain_vs_better_D',lambda v:int((v>1.e-12).sum())),losses_both=('gain_vs_worse_D',lambda v:int((v< -1.e-12).sum())),
        NH_gain_min=('NH_gain_from_reference','min'),NH_gain_max=('NH_gain_from_reference','max'))
    save(groups,out/'corners_summary.csv')
    print(b.groupby(['pool','status']).size())
    print(p.query("center=='CSV'").pivot(index='pool',columns='forecast',values='regret').T)
    print(groups.query("pool=='drop_mixed'").to_string(index=False))
if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('--out',type=Path,default=P.parent/'results')
    main(parser.parse_args().out)
