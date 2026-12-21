"""Reconstruct summaries and contrast signs from saved decisions. No data downloads."""
import csv,hashlib,json,math
from pathlib import Path
from statistics import fmean
from collections import Counter
ROOT=Path(__file__).resolve().parent
SYN=ROOT.parents[1]
def load(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(name):
    with (ROOT/'out'/(name+'.csv')).open(newline='') as f:return list(csv.DictReader(f))
def close(a,b):
    assert math.isclose(float(a),float(b),abs_tol=1e-8,rel_tol=1e-8),(a,b)

def run():
    meta=load('frozen/manifest.json');summaries=rows('summary')
    for p in [ROOT/'lock_bio.py',ROOT/'PROTOCOL.md',SYN/'advance/positions/lock_site.py',SYN/'advance/forest/forest.py',SYN/'transfer/plan.py']:
        assert sha(p)==meta['files'][p.name]
    assert len(meta['tasks'])==len(summaries)==10
    scope={'scaffold':[0,0,0],'formula':[0,0,0]}
    for summary in summaries:
        task=summary['task'];src,mode=task.split('_')
        path=ROOT/'frozen'/(task+'.json');m=meta['tasks'][task]
        assert sha(path)==m['sha']
        menus=load(path);n=len(menus)
        details=[r for r in rows('bygroup') if r['task']==task]
        assert n==len(details)==int(summary['n'])==m['n']
        assert [int(r['group']) for r in details]==list(range(n))
        assert int(summary['reads'])==2*n
        assert len(set(r['block'] for r in details))==int(summary['blocks'])
        for field in ['train','pairs','products','ties','distinct_pair']:assert m[field]==int(summary[field])
        ids=[i for g in menus for i in g['idx']]
        assert len(set(ids))==len(ids)==m['products'] and min(ids)>=0 and max(ids)<m['raw']
        assert Counter(str(len(g['idx'])) for g in menus)==m['size_counts']
        if mode=='scaffold':
            assert all(len(g['tags'])==1 for g in menus)
            assert len({g['tags'][0] for g in menus})==n
        scope[mode]=[v+w for v,w in zip(scope[mode],[n,len(ids),2*n])]
        feasible={0}
        for g in menus:
            size=len(g['idx']);assert 3<=size<=8
            feasible|={k+size for k in feasible}
            assert g['two']==[0,1] and len(g['pair'])==2
            for i,opts in enumerate(g['away']):
                assert len(set(opts))==len(opts)>0 and i not in opts and max(opts)<size
        assert (2*n in feasible)==m['whole']==bool(summary['whole'])
        for arm in ['two','pair','mix0','mix1','mix2','mix3','mix4']+(['whole'] if m['whole'] else []):
            assert sum(len(g[arm]) for g in menus)==2*n
            for g,r in zip(menus,details):
                z=g[arm];k=len(z);size=len(g['idx'])
                assert int(r['size'])==size and (k==0 or (k>=2 and z[0]==0 and z==sorted(set(z)) and max(z)<size))
                if arm=='whole':assert k==0 or k==size
                if not k:close(r[arm],r['prior'])
                if k==size:close(r[arm],0)
                assert float(r[arm])>=-1e-8 and float(r[arm])<=float(r['prior'])+1e-8
        assert sum(g['two']!=g['pair'] for g in menus)==m['distinct_pair']
        for k in ('prior','uniform','random','diverse','two','pair','mix0','mix1','mix2','mix3','mix4','whole'):
            if summary[k]:close(fmean(float(r[k]) for r in details),summary[k])
        partial=[0<len(g['mix0'])<len(g['idx']) for g in menus]
        assert sum(partial)==int(summary['partial'])
        assert sum(not g['mix0'] for g in menus)==int(summary['skipped'])
        masked=fmean(float(r['prior'] if hit else r['mix0']) for hit,r in zip(partial,details))
        close(masked,summary['masked'])
        assert sum(hit and float(r['prior'])>float(r['mix0'])+1e-10 for hit,r in zip(partial,details))==int(summary['partial_improved'])
        gain=float(summary['prior'])-float(summary['mix0'])
        if summary['share']:close((masked-float(summary['mix0']))/gain,summary['share'])
        else:close(gain,0)
        comparisons=[q for q in rows('contrasts') if q['task']==task]
        assert len(comparisons)==5+int(m['whole'])
        for z in comparisons:
            x=[float(r['mix0'])-float(r[z['against']]) for r in details]
            close(fmean(x),z['delta'])
            assert sum(i< -1e-10 for i in x)==int(z['wins'])
            assert sum(i>1e-10 for i in x)==int(z['losses'])
            assert int(z['wins'])+int(z['losses'])+int(z['ties'])==n
            leave=[fmean(v for v,r in zip(x,details) if r['block']!=k) for k in {r['block'] for r in details}]
            close(min(leave),z['left_min']);close(max(leave),z['left_max'])
            assert float(z['lo'])<=float(z['hi'])
    assert scope=={'scaffold':[261,1168,522],'formula':[104,349,208]}
    o=load('overlap.json')
    assert o['primary_unique']==1032 and o['either_unique']==1274 and len(o['intersections'])==45
    print('PASS bio schedules, decisions, contrast summaries and leave-one-block checks',scope)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    run()
