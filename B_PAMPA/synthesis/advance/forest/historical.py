"""Decompose the two observed retention reversals using the six legacy plans."""
from lock import *
from score import table
oldnames=['brad','esol','lipo','0390','0391','0186']
def old(src,rc,tc):
    t=src in P.FILES
    data=SYN/('transfer' if t else 'retention')
    menus=json.loads((data/'frozen'/(src+'.json')).read_text())
    if t:
        r=P.load(src,tc)
        structures=[u['smiles'] for u in r]
        val=[P.utility(src,u) if valid(u[{'brad':'mpC','esol':'measured log solubility in mols per litre','lipo':'exp'}[src]]) else None for u in r]
        s=json.loads((data/'LOCK.json').read_text())['sources'][src]['scale']
    else:
        r=list(csv.DictReader((rc/(src+'_rtdata_isomeric_success.tsv')).open(),delimiter='\t'))
        structures=[u['smiles.std'] for u in r]
        val=[float(u['rt']) for u in r];s=json.loads((data/'frozen/seal.json').read_text())['datasets'][src]['scale']
    return menus,structures,val,s
def oldkeys(rc,tc):
    return {Chem.MolToSmiles(Chem.MolFromSmiles(st[i]),False) for src in oldnames for ms,st,v,_ in [old(src,rc,tc)] for g in ms for i in g['first']}
def analyze(out,rc,tc):
    P.RDLogger.DisableLog('rdApp.*');out.mkdir(exist_ok=True,parents=True)
    stats=[];cases=[];decomp=[]
    for src in oldnames:
        ms,st,v,s=old(src,rc,tc)
        qs,checked=policy(ms,st,s)
        z=[]
        for k,(g,q) in enumerate(zip(ms,qs)):
            vals=np.array([v[j] for j in g['first']]);actual=np.array([v[j] for j in g['second']])
            if src not in P.FILES:
                assert g['flex']==sorted(q['flex']) and g['whole']==sorted(q['whole'])
            entry={}
            for arm in ['prior','pair','two','flex','whole','restricted','forest']:
                idx=sorted(q[arm]);i=max(idx,key=lambda j:vals[j]) if idx else 0
                loss=actual.max()-actual[i]
                entry[arm]=loss
                cases.append(dict(src=src,menu=k,arm=arm,n=len(vals),paid=len(idx),loss=loss,bound=risk(q['cert'],idx)/1e9))
            stage='skip' if not q['flex'] else ('full' if len(q['flex'])==len(vals) else 'partial')
            z.append((k,stage,entry['flex']-entry['whole'],len(set(g['mu']))==1))
        for arm in ['prior','pair','two','flex','whole','restricted','forest']:
            a=[r for r in cases if r['src']==src and r['arm']==arm]
            stats.append(dict(src=src,arm=arm,n=len(a),reads=sum(r['paid'] for r in a),loss=np.mean([r['loss'] for r in a]),bound=np.mean([r['bound'] for r in a])))
        i=max(z,key=lambda x:x[2])[0];total=sum(c[2] for c in z)
        decomp.append(dict(src=src,n=len(z),total=total,netmean=total/len(z),wins=sum(c[2]<-1e-10 for c in z),losses=sum(c[2]>1e-10 for c in z),
             worst_index=i,worst_delta=z[i][2],omitted=(total-z[i][2])/(len(z)-1),tied_means=sum(c[3] for c in z),
             **{k:sum(c[2] for c in z if c[1]==k) for k in ['skip','partial','full']}))
    table(out/'legacy.csv',stats);table(out/'legacy_cases.csv',cases);table(out/'reversal.csv',decomp)
if __name__=='__main__':
    a=argparse.ArgumentParser()
    for k in ['out','retention','transfer']:a.add_argument('--'+k,required=True,type=Path)
    r=a.parse_args();analyze(r.out,r.retention,r.transfer)
