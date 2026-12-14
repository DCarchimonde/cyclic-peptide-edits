"""Evaluate fixed schedules against unrounded public outcomes."""
from protect import *
from score import table,draws,link

def score(plans,cache,rt,out):
    out.mkdir(exist_ok=True,parents=True)
    rows=[]; comparisons=[]; details=[]
    for src in sources:
        plan=json.loads((plans/(src+'.json')).read_text())
        ret=src.startswith('0')
        file=SYN/('retention' if ret else 'transfer')/'frozen'/(src+'.json')
        menus=json.loads(file.read_text())
        if ret:
            raw=rt/(src+'_rtdata_isomeric_success.tsv')
            seal=json.loads((SYN/'retention/frozen/seal.json').read_text())
            assert P.checksum(raw)==seal['source'][raw.name]
            with raw.open(encoding='utf-8-sig') as f:
                vals=[float(v['rt']) for v in csv.DictReader(f,delimiter='\t')]
            get_y=lambda i:vals[i]
        else:
            data=P.load(src,cache)
            get_y=lambda i:P.utility(src,data[i])
        first,second=[[np.array([get_y(j) for j in g[col]]) for g in menus] for col in ('first','second')]
        methods={'zero':[[[] for g in menus]],'pair':[[[0,g['pair']] for g in menus]],
                 'whole':[plan['whole']],'flex':[plan['flex']],
                 'full':[[list(range(len(g['first']))) for g in menus]],'quarter':plan['schedules']}
        r=float(F(plan['max_fraction']))
        cluster=link(menus)
        bootstrap=draws(cluster)
        for name,read,actual in ([('A_P',first,second),('P_A',second,first),('A_A',first,first)]
                                 if src=='brad' else [(src,first,second)]):
            values={}
            quality={}
            for method,panel_law in methods.items():
                scores=[];objective=[]
                for panel in panel_law:
                    score=[];total=0
                    for j,(ids,x,y) in enumerate(zip(panel,read,actual)):
                        assert ids==sorted(set(ids)) and (not ids or ids[0]==0)
                        use=ids or [0]
                        pick=use[int(np.argmax(x[use]))]
                        score.append((y.max()-y[pick],float(y.max()==y[pick]),float(y[pick]<y[0])))
                        total+=plan['utilities'][j][str(len(ids))]
                    scores.append(score);objective.append(total*1e-9/len(menus))
                values[method]=np.mean(scores,axis=0)
                quality[method]=np.mean(objective)
            values['maximal']=r*values['full']+(1-r)*values['zero']
            quality['maximal']=r*quality['full']
            alpha=.25/r
            values['mix']=alpha*values['maximal']+(1-alpha)*values['flex']
            quality['mix']=alpha*quality['maximal']+(1-alpha)*quality['flex']
            for method,x in values.items():
                floor={'zero':0,'pair':0,'whole':0,'flex':0,'quarter':.25,'full':1,'maximal':r,'mix':.25}[method]
                if name not in ['A_P','P_A']:
                    assert np.all(x[:,0] <= (1-floor)*values['zero'][:,0]+1e-10)
                rows.append(dict(task=name,policy=method,groups=len(menus),floor=floor,
                    reads={'zero':0,'full':plan['products']}.get(method,plan['B']),
                    model_gain=quality[method],loss=x[:,0].mean(),hit=x[:,1].mean(),
                    harmful=x[:,2].mean()))
            assert quality['quarter']>=quality['mix']-1e-9
            for method in ['zero','flex','whole','maximal','mix','pair']:
                delta=values['quarter'][:,0]-values[method][:,0]
                lo,hi=np.quantile(bootstrap@delta,[.025,.975])
                comparisons.append(dict(task=name,against=method,delta=delta.mean(),lo=lo,hi=hi,
                    units=len(set(cluster)),better=(delta<-1e-10).sum(),worse=(delta>1e-10).sum()))
            for j,g in enumerate(menus):
                details.append(dict(task=name,menu=j,link=cluster[j],size=len(g['first']),
                                **{k:values[k][j,0] for k in values}))
            print(name,' '.join(f'{k}={v[:,0].mean():.6f}' for k,v in values.items()))
    for f,d in [('summary',rows),('contrast',comparisons),('groups',details)]:
        table(out/(f+'.csv'),d)

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--cache',type=Path,default=SYN/'transfer/cache')
    a.add_argument('--rt',type=Path,default=ROOT/'runs/retention')
    a.add_argument('--plans',type=Path,default=DIR/'plans')
    a.add_argument('--out',type=Path,default=DIR/'out')
    o=a.parse_args()
    score(o.plans,o.cache,o.rt,o.out)
