"""Evaluate locked retention-time plans after checking file and source identities."""
from lock import *
from score import draws,link,table as save_csv

def run(cache,folder,out):
    out.mkdir(exist_ok=True,parents=True)
    seal=P.json.loads((folder/'seal.json').read_text())
    assert seal['source']==fetch(cache) and seal['protocol']==P.checksum(base/'PROTOCOL.md')
    for file in [Path(P.__file__),Path(Q.__file__),base/'lock.py',base/'prepare.py']:
        assert seal['code'][file.name]==P.checksum(file)
    summary=[];contrast=[];details=[]
    for src in ids:
        spec=seal['datasets'][src]
        if 'plan' not in spec:continue
        plan=folder/(src+'.json')
        assert P.checksum(plan)==spec['plan']
        menus=P.json.loads(plan.read_text())
        r=rows(cache,src)
        n=len(menus)
        assert n==spec['counts']['groups'] and sum(len(g['first']) for g in menus)==spec['counts']['products']
        linked=link(menus)
        uw=draws(np.arange(n));lw=draws(linked)
        losses={}
        all_y=[np.array([float(r[i]['rt']) for i in g['first']]) for g in menus]
        for mode in ('prior','two','pair','whole','flex','ignore'):
            data=[]
            for j,(g,y) in enumerate(zip(menus,all_y)):
                assert np.isfinite(y).all() and len(y)>=3
                opts={'prior':[],'two':[0,1],'pair':[0,g['pair']],'whole':g['whole'],
                     'flex':g['flex'],'ignore':g['flex'] if len(g['flex'])==len(y) else []}
                paid=opts[mode] if mode!='ignore' else g['flex']
                # Only query the purchased subset for the choice. Sort tied readings by prior.
                visible={i:y[i] for i in sorted(opts[mode])}
                chosen=max(visible,key=visible.get) if visible else 0
                loss=max(y)-y[chosen]
                assert loss<=max(y)-y[0]+1.e-11
                data.append((loss,loss<=1.e-10,len(paid),len(paid)==len(y),0<len(paid)<len(y),y[chosen]>y[0]))
                details.append(dict(src=src,menu=j,k=len(y),cluster=linked[j],mode=mode,loss=loss,reads=len(paid),choice=chosen))
            a=np.array(data)
            assert a[:,2].sum()==(0 if mode=='prior' else 2*n)
            losses[mode]=a[:,0]
            scale=losses['prior'].mean()
            assert scale>0
            summary.append(dict(src=src,method=mode,menus=n,products=spec['counts']['products'],
              clusters=len(set(linked)),largest=max(np.bincount(linked)),spend=int(a[:,2].sum()),
              full=int(a[:,3].sum()),partial=int(a[:,4].sum()),improved=int(a[:,5].sum()),
              loss=a[:,0].mean(),ratio=a[:,0].mean()/scale,hit=a[:,1].mean()))
        for mode in losses:
            if mode=='flex':continue
            delta=losses['flex']-losses[mode]
            m=delta.mean()
            u,v=np.quantile(uw@delta,[.025,.975]); x,z=np.quantile(lw@delta,[.025,.975])
            contrast.append(dict(src=src,comparator=mode,delta=m,scaled=m/scale,q025=u,q975=v,
                linked025=x,linked975=z,better=int((delta<0).sum()),worse=int((delta>0).sum())))
    save_csv(out/'scores.csv',summary);save_csv(out/'paired.csv',contrast)
    save_csv(out/'groups.csv',details)
    print('Sources favoring flexible over whole:',[r['src'] for r in contrast if r['comparator']=='whole' and r['delta']<0])
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--cache',type=Path,required=True);a.add_argument('--plans',type=Path,default=base/'frozen')
    a.add_argument('--out',type=Path,required=True)
    opts=a.parse_args();run(opts.cache,opts.plans,opts.out)
