"""Compute losses from frozen schedules, keeping source units separate."""
from fit import *
from evaluate import interval,choose,link,table,oldkeys
def score2(folder,out,rc,tc,cache):
    out.mkdir(exist_ok=True,parents=True);check(cache);P.RDLogger.DisableLog('rdApp.*')
    a=json.loads((folder/'index.json').read_text())
    assert a['code']==P.checksum(HERE/'fit.py') and a['protocol']==P.checksum(HERE/'PROTOCOL.md')
    old=oldkeys(rc,tc)
    used=set();raw={};keys={};stats=[];lines=[];intervals=[]
    for s in names+list(more):
        raw[s]=load_src(s,cache)
        if s in names:
            for m in json.loads((BASE/'frozen'/(s+'.json')).read_text()):
                for i in m['indices']:used.add(Chem.MolToSmiles(Chem.MolFromSmiles(raw[s][i][0]),False))
    for s,meta in a['tasks'].items():
        if 'plan' not in meta:continue
        p=folder/(s+'.json');assert P.checksum(p)==meta['plan']
        ms=json.loads(p.read_text());lab=link(ms)
        keys[s]={Chem.MolToSmiles(Chem.MolFromSmiles(raw[s][i][0]),False) for q in ms for i in q['idx']}
        x=[np.array([raw[s][i][1] for i in q['idx']]) for q in ms]
        v=[np.array([raw[s][i][2] for i in q['idx']]) for q in ms] if s in ('tb','tm') else x
        info={k:meta[k] for k in ['menus','products','training','pairs','scale','pair_scale']}
        info.update(task=s,overlap_legacy=len(keys[s]&old),overlap_six=len(keys[s]&used),clusters=len(set(lab)),largest=max(np.bincount(lab)))
        losses={}
        for arm in ['pair','pair_c','flex','flex_c','forest','forest_c','flex_counts','forest_counts']:
            y=[]
            for j,q in enumerate(ms):
                ids=q[arm];assert (not ids) or (len(ids)>=2 and 0 in ids and len(ids)==len(set(ids)))
                cand=choose(ids,{k:x[j][k] for k in ids},0)
                loss=max(v[j])-v[j][cand]
                y.append(loss)
                lines.append(dict(task=s,group=j,arm=arm,reads=len(ids),loss=loss))
            assert sum(len(q[arm]) for q in ms)==2*len(ms)
            losses[arm]=np.array(y);info[arm]=np.mean(y);info['skip_'+arm]=sum(not q[arm] for q in ms)
        for m,n in [('forest_c','forest'),('forest_c','flex_c'),('flex_c','flex'),('pair_c','pair'),('flex_counts','flex'),('forest','flex_counts')]:
            diff=losses[m]-losses[n];ll,hh=interval(diff,lab)
            intervals.append(dict(task=s,policy=m,against=n,difference=diff.mean(),lo=ll,hi=hh))
        stats.append(info)
        print(s,' '.join('%s %.6g'%(k,info[k]) for k in ('scale','pair_scale','forest','forest_c','flex','flex_c','flex_counts','pair_c')),flush=True)
    assert set(more)<=set(keys)
    table(out/'summary.csv',stats);table(out/'intervals.csv',intervals);table(out/'instances.csv',lines)
    P.save(out/'cross.json',dict(distinct=len(set.union(*(keys[k] for k in more))),overlap={t+'_'+s:len(keys[t]&keys[s]) for t,s in combinations(more,2)}))
if __name__=='__main__':
    a=argparse.ArgumentParser()
    for k in ['plans','out','retention','transfer','cache']:a.add_argument('--'+k,type=Path,required=True)
    k=a.parse_args()
    score2(k.plans,k.out,k.retention,k.transfer,k.cache)
