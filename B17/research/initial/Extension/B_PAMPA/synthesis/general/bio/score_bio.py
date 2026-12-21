"""Compare frozen schedules on the hidden slots of the same published table."""
from lock_bio import *
from evaluate import interval,link,table

def score(cache,plans,out):
    P.RDLogger.DisableLog('rdApp.*');out.mkdir(parents=True,exist_ok=True)
    manifest=json.loads((plans/'manifest.json').read_text())
    assert all(manifest['files'][p.name]==P.checksum(p) for p in files)
    assert manifest['sources']=={k:list(v) for k,v in DB.items()}
    overview=[];records=[];contrasts=[]
    for task,meta in manifest['tasks'].items():
        src,mode=task.split('_')
        path=plans/(task+'.json')
        assert P.checksum(path)==meta['sha']
        menus=json.loads(path.read_text())
        rows=rowset(src,cache);groups=link(menus);n=len(menus)
        if mode=='scaffold':assert len(set(groups))==n
        arms=['prior','uniform','random','diverse','two','pair','mix0','mix1','mix2','mix3','mix4']
        if meta['whole']:arms.append('whole')
        regrets={a:[] for a in arms}
        for j,g in enumerate(menus):
            y=np.array([label(rows[i],src) for i in g['idx']])
            m=len(y)
            alt={'prior':y[0],'uniform':np.mean(y),
                'random':np.mean([max(y[h],y[k]) for h,k in combinations(range(m),2)]),
                'diverse':np.mean([np.mean([max(y[h],y[k]) for k in b]) for h,b in enumerate(g['away'])])}
            rec=dict(task=task,group=j,block=int(groups[j]),size=m)
            for a in arms:
                value=alt[a] if a in alt else max(y[h] for h in (g[a] or [0]))
                v=max(y)-value
                regrets[a].append(v);rec[a]=v
            if not meta['whole']:rec['whole']=''
            records.append(rec)
        u={a:np.array(v) for a,v in regrets.items()}
        partial=np.array([0<len(g['mix0'])<len(g['idx']) for g in menus])
        dx=u['prior']-u['mix0']
        assert min(dx)>=-1e-9
        info={k:meta[k] for k in ('train','pairs','n','products','ties','distinct_pair')}
        info.update(task=task,blocks=len(set(groups)),reads=2*n,partial=int(partial.sum()),
              skipped=sum(not g['mix0'] for g in menus),
              masked=np.where(partial,u['prior'],u['mix0']).mean(),
              share=dx[partial].sum()/dx.sum() if dx.sum()>0 else "",partial_improved=int((dx[partial]>1e-10).sum()))
        info.update({a:v.mean() for a,v in u.items()})
        if not meta['whole']:info['whole']=''
        overview.append(info)
        for a in ('whole','two','pair','random','diverse','mix4'):
            if a not in u:continue
            v=u['mix0']-u[a];lo,hi=interval(v,groups)
            masked=[v[groups!=j].mean() for j in set(groups)]
            contrasts.append(dict(task=task,against=a,delta=v.mean(),lo=lo,hi=hi,left_min=min(masked),left_max=max(masked),
                               wins=int((v< -1e-10).sum()),losses=int((v>1e-10).sum()),ties=int((abs(v)<=1e-10).sum())))
    table(out/'summary.csv',overview);table(out/'bygroup.csv',records);table(out/'contrasts.csv',contrasts)

if __name__=='__main__':
    a=argparse.ArgumentParser()
    for k in ('cache','plans','out'):a.add_argument('--'+k,required=True,type=Path)
    q=a.parse_args();score(q.cache,q.plans,q.out)
