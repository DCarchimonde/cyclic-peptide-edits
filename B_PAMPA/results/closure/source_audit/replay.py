"""Self-contained evaluation from design orders. No network or cheminformatics dependencies."""
from itertools import product
from pathlib import Path
from argparse import ArgumentParser
import numpy as np
import pandas as pd

P=Path(__file__).resolve().parent/'inputs'
X=pd.read_csv(P/'slots.csv',dtype={'variant':str}).set_index('slot')
K=np.loadtxt(P/'gram.csv',delimiter=',')
ORD=pd.read_csv(P/'plans.csv')
REF=pd.read_csv(P/'archive_reference.csv').set_index('policy')
T=pd.read_csv(P/'ly_candidates.csv').set_index('name')
N=X.query("source=='2024_Ly'").reset_index().set_index('name').loc[T.index,'slot'].to_numpy()
Y=X.log10.to_numpy()
assert np.max(abs(K-K.T))<1e-12 and np.allclose(Y[N],-T.CSV_mean)
assert X.groupby('product').log10.nunique().max()==1
policies=sorted(ORD.policy.unique())+['uniform']
assert set(policies)==set(REF.index)

def save(df,path):df.to_csv(path,index=False,float_format='%.13g',lineterminator='\n')
def grids(version,keys=None):
    data=X[X[version]==1]
    orders=ORD[ORD.version==version]
    plans={k:g[['left','right']].to_numpy() for k,g in orders.groupby(['team','policy','budget'],sort=False)}
    if keys is None:keys=policies
    for team,q in data.groupby('cluster'):
        refs=data[data.cluster!=team]
        assert not set(refs.flat)&set(q.flat)
        for pol in keys:
            for b in range(1,9):
                z=np.zeros((len(q),len(Y)))
                if pol!='uniform':
                    order=plans[team,pol,b]
                    assert order.shape==(b,2) and set(order.ravel())<=set(refs.index)
                    i,j=order.T
                    assert refs.loc[i].backbone.nunique()==b and np.array_equal(X.group_id[i].values,X.group_id[j].values)
                    D=np.eye(len(Y))[i]-np.eye(len(Y))[j]
                    G=D@K@D.T+.25*np.eye(b)
                    V=K[q.index]@D.T
                    z=V@np.linalg.solve(G,D)
                    R=np.linalg.cholesky(G)
                    np.testing.assert_allclose(z@Y,V@np.linalg.solve(R.T,np.linalg.solve(R,D@Y)),atol=1e-12,rtol=0.)
                for mid,g in q.groupby('group_id',sort=False):
                    idx=g.index.to_numpy()
                    article=q[q.source==g.iloc[0].source]
                    core=article[article.backbone==g.iloc[0].backbone]
                    w=1/(data.cluster.nunique()*q.source.nunique()*article.backbone.nunique()*core.group_id.nunique()*8)
                    yield team,pol,b,mid,idx,z[q.index.get_indexer(idx)],w

def predictions(y,inds,M,truth=None):
    s=M@y
    t=y[inds] if truth is None else truth[inds]
    win=(s>=s.max(axis=0)-1e-7)
    prob=win/win.sum(axis=0)
    gap=t.max(axis=0)-t
    return (prob*gap).sum(axis=0),(prob*(gap<=1e-7)).sum(axis=0)

def evaluate(sets):
    rows=[]
    for version,labels in sets.items():
        y=np.stack(list(labels.values()),axis=1)
        for team,pol,b,mid,inds,M,w in grids(version):
            gap,hit=predictions(y,inds,M)
            for j,name in enumerate(labels):
                rows.append([version,name,team,pol,b,mid,w,gap[j],hit[j]])
    v=pd.DataFrame(rows,columns='pool scenario team policy pairs group_id weight regret hit'.split())
    v['wregret']=v.weight*v.regret
    v['whit']=v.weight*v.hit
    def reduce(cols):
        d=v.groupby(['pool','scenario','policy']+cols,as_index=False)[['wregret','whit','weight']].sum()
        return d.assign(regret=d.wregret/d.weight,hit=d.whit/d.weight).drop(columns=['wregret','whit'])
    d=reduce([])
    np.testing.assert_allclose(d.weight,1)
    a=d.query("scenario=='CSV'").set_index('policy').loc[REF.index]
    np.testing.assert_allclose(a[['regret','hit']],REF[['regret','hit']],atol=1e-11,rtol=0)
    return d,reduce(['team']),reduce(['pairs']),v.drop(columns=['wregret','whit'])

def replay_draws(version,ys,truth=None):
    keys=['leading','greedy','exchange','uniform']
    totals={p:np.zeros(ys.shape[1]) for p in keys}
    for team,pol,b,mid,idx,M,w in grids(version,keys):
        totals[pol]+=w*predictions(ys,idx,M,truth)[0]
    return pd.DataFrame(totals)

def main(out):
    out.mkdir(exist_ok=True,parents=True)
    p=T[['pe_1','pe_2','pe_3']].to_numpy()
    m=T[['mlog_1','mlog_2','mlog_3']].to_numpy()
    diff=np.abs(-np.log10(p)-m)
    assert diff.max() <.008
    a=T.copy()
    a['mean_printed_mlog']=m.mean(axis=1)
    a['sd_printed_mlog']=m.std(axis=1,ddof=1)
    a['mean_from_Papp']=-np.log10(p).mean(axis=1)
    a['sd_from_Papp']=np.log10(p).std(axis=1,ddof=1)
    a['max_abs_Papp_mlog_error']=diff.max(axis=1)
    a['csv_minus_S3']=a.CSV_mean-a.S3_mean
    a['article_minus_S3']=a.article_mean-a.S3_mean
    assert np.max(abs(a.S3_mean-a.mean_from_Papp))<.008
    assert np.max(abs(a.S3_std-a.sd_from_Papp))<.008
    save(a.reset_index(),out/'Ly_discrepancies.csv')
    contrasts=[]
    for i in (0,2,4):
        z=m[i+1][None,:]-m[i][:,None]
        sign=np.sign(T.CSV_mean.iloc[i+1]-T.CSV_mean.iloc[i])
        contrasts.append([T.index[i][:2]+'a',T.hours.iloc[i],T.hours.iloc[i+1],T.index[i] if sign>0 else T.index[i+1],
                          T.CSV_mean.iloc[i+1]-T.CSV_mean.iloc[i],T.S3_mean.iloc[i+1]-T.S3_mean.iloc[i],
                          int(np.sum(z*sign>0)),int(np.sum(z*sign<0)),int(np.sum(z==0)),z.min(),z.max()])
    save(pd.DataFrame(contrasts,columns='parent c_hours d_hours CSV_best c_minus_d_log10_CSV c_minus_d_log10_S3 agree reverse tied min_diff max_diff'.split()),out/'Ly_pairs.csv')
    labels={'CSV':Y}
    for key,values in [('article_tables',T.article_mean),('S3_means',T.S3_mean),('S3_mlog_recomputed',m.mean(axis=1)),('S3_Papp_recomputed',-np.log10(p).mean(axis=1))]:
        v=Y.copy()
        v[N]=-np.asarray(values)
        labels[key]=v
    chosen={'archive':labels,'drop_mixed':{'remove_14_18':Y},'drop_Ly':{'remove_Ly':Y}}
    summary,team,budget,cells=evaluate(chosen)
    pieces=[]
    for ver in chosen:
        x=X[X[ver]==1]
        pieces.append([ver,len(x),x['product'].nunique(),x.group_id.nunique(),x.backbone.nunique(),x.flat.nunique(),x.source.nunique(),x.cluster.nunique(),x[x.parent.notna()].group_id.nunique()])
    save(pd.DataFrame(pieces,columns='pool slots products menus backbones connectivities sources teams measured_parent_menus'.split()),out/'population.csv')
    for key,frame in [['summary',summary],['teams',team],['budgets',budget],['cells',cells]]:save(frame,out/(key+'.csv'))
    print(summary.pivot(index='scenario',columns='policy',values='regret').round(6).to_string())
    # Exhaustive combinations of one displayed mlog reading for each eligible Ly compound.
    # No assumption that equally indexed columns are paired or that combinations are equiprobable.
    dfs=[]; records=[]
    for ver,active in [('archive',np.arange(6)),('drop_mixed',np.arange(4,6))]:
        ix=np.array(list(product(range(3),repeat=len(active))))
        ys=np.repeat(Y[:,None],len(ix),axis=1)
        ys[N[active]]=(-m[active,ix]).T
        for role,truth in [('all',None),('reference_only',Y[:,None])]:
            d=replay_draws(ver,ys,truth)
            ds=d.assign(pool=ver,role=role,columns_used=[''.join(map(str,z+1)) for z in ix])
            dfs.append(ds)
            gain=d[['greedy','exchange']].min(axis=1)-d.leading
            records.append([ver,role,len(ix),int((gain>1e-12).sum()),float(gain.min()),float(gain.max()),float(d.leading.min()),float(d.leading.max())])
    save(pd.concat(dfs,ignore_index=True),out/'Ly_sweeps.csv')
    save(pd.DataFrame(records,columns='pool role combinations leading_beats_both min_gain max_gain leading_min leading_max'.split()),out/'Ly_sweeps_summary.csv')
    print(records)
if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('--out',type=Path,default=P.parent/'results')
    main(parser.parse_args().out)
