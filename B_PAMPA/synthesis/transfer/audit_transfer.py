"""Recheck identities, fixed allocations, published scores and numerical routines."""
from pooled import *
import itertools
extra={
 'database.txt':('https://raw.githubusercontent.com/MobleyLab/FreeSolv/9d8a8097d587a6c084befbb2abde6dd2a0f31ba3/database.txt','2d13f095713bc39b85f85dd7b4e5483fbb12fc694bf253bb1d92a4c4d484f260'),
 'jm1c02090_si_001.csv':('https://api.figshare.com/v2/file/download/36375526','4c75af7cbace883dfb0bc0106fc68df99dddb765f37a88938721548982445cad')}
def source_extra(cache,fetch):
 for name,(url,h) in extra.items():
  p=cache/name
  if not p.exists() and fetch:p.write_bytes(urllib.request.urlopen(url,timeout=60).read())
  if checksum(p)!=h:raise ValueError(name)
def keys(smis):
 return {Chem.MolToSmiles(Chem.MolFromSmiles(s),False) for s in smis}
def brute():
 rng=np.random.default_rng(234)
 for _ in range(30):
  cases=[]
  for _ in range(4):
   n=rng.integers(3,6)
   cases.append({k:(int(rng.integers(2000)),[0]*k) for k in (0,*range(2,n+1))})
  for whole in (True,False):
   vals=[sum(c[k][0] for c,k in zip(cases,ks)) for ks in product(*cases) if sum(ks)==8 and
          (not whole or all(k in [0,max(c)] for k,c in zip(ks,cases)))]
   if vals:
    ix=dp(cases,whole)
    assert sum(c[len(g)][0] for c,g in zip(cases,ix))==max(vals)
def run_audit(cache,plans,out,download):
 RDLogger.DisableLog('rdApp.*')
 source_extra(cache,download)
 brute()
 historical=dict(
  freesolv=keys(r.split(';')[1].strip() for r in (cache/'database.txt').read_text().splitlines() if r and not r.startswith('#')),
  macro=keys(r['SMILES'] for r in csv.DictReader((cache/'jm1c02090_si_001.csv').open(encoding='utf-8-sig'))),
  pampa=keys(r['smiles'] for r in csv.DictReader(Path('../../data/processed/pampa.csv').open(encoding='utf-8-sig'))))
 schedules=list(csv.DictReader((out/'pooled_plans.csv').open()))
 report={}; allsets={};sens=[]; expected=list(csv.DictReader((out/'pooled.csv').open())); errors=[]
 for src in FILES:
  path=plans/(src+'.json')
  pinned=json.loads(Path('LOCK.json').read_text())['sources'][src]
  assert checksum(path)==pinned['plan']
  menus=json.loads(path.read_text())
  rows=load(src,cache)
  training,ts,stats=partition(src,rows)
  trainkeys=set(k for k,_ in training)
  testkeys=set(k for g in ts for k,*_ in g)
  ts_cf={frozenset(i for k,i,j in g) for g in ts}
  assert ts_cf=={frozenset(g['first']) for g in menus}
  assert not trainkeys & testkeys
  assert sum(len(g['first']) for g in menus)==len(testkeys)
  assert len({identity(src,rows[g['first'][0]])[2] for g in menus})==len(menus)
  for g in menus:
   assert len({identity(src,rows[j])[2] for j in g['first']+g['second']})==1
   for i,j in zip(g['first'],g['second']):
    assert identity(src,rows[i])[1]==identity(src,rows[j])[1]
    if src=='brad': assert (rows[i]['source'],rows[j]['source'])==TAGS
  allsets[src]=testkeys
  train_tags={digest(MurckoScaffold.MurckoScaffoldSmiles(mol=Chem.MolFromSmiles(s)))[:24] for s in trainkeys}
  report[src]=dict(test_against_prior_archives={k:len(testkeys & v) for k,v in historical.items()},
   train_test_connectivity=0,train_test_formula=0,menus_sharing_nonempty_scaffold_with_training=sum(bool(set(g['tags'])&train_tags) for g in menus))
  tabs=[x for x in schedules if x['test']==src and int(x['seed'])==0]
  assert len(tabs)==len(menus)
  for reverse in ([False,True] if src=='brad' else [False]):
   name=('P_A' if reverse else 'A_P') if src=='brad' else src
   measures=[]
   for i,(g,c) in enumerate(zip(menus,tabs)):
    assert i==int(c['group'])
    a,b=([utility(src,rows[j]) for j in g[k]] for k in ('first','second'))
    if reverse:a,b=b,a
    ix=[int(x) for x in c['hybrid'].split()]
    f=list(range(int(c['whole_mc'])))
    j=[0,g['pair']]
    assert len(set(ix))==len(ix) and (not ix or set(ix)>=set(j))
    assert not f or len(f)==len(a)
    def regret(p):
     winner=max(p,key=lambda j:(a[j],-j)) if p else 0
     return max(b)-b[winner]
    measures.append(dict(hybrid=regret(ix),whole_mc=regret(f),locked_pair=regret(j),
      hybrid_ignore_partial=regret(ix if len(ix)==len(a) else []),prior=regret([]),
      same=any(q==z for q,z in zip(a,b)),n=len(ix),nwhole=len(f),worse=regret(ix)>regret([])))
   assert sum(q['n'] for q in measures)==sum(q['nwhole'] for q in measures)==2*len(menus)
   for k in ('hybrid','whole_mc','locked_pair','hybrid_ignore_partial'):
    observed=np.mean([q[k] for q in measures])
    published=[float(t['loss']) for t in expected if t['test']==name and t['seed']=='0' and t['plan']==k]
    assert len(published)==1
    errors.append(abs(observed-published[0]))
   component=link(menus); giant=Counter(component).most_common(1)[0][0]
   for omit in ['none','matching','largest','both'] if src=='brad' else ['none','largest']:
    z=[q for i,q in enumerate(measures) if not(omit in ('matching','both') and q['same']) and not(omit in ('largest','both') and component[i]==giant)]
    sens.append(dict(test=name,omit=omit,groups=len(z),hybrid_reads=sum(q['n'] for q in z),
     whole_reads=sum(q['nwhole'] for q in z),worse=sum(q['worse'] for q in z),**{
     k:np.mean([q[k] for q in z]) for k in ('prior','hybrid','whole_mc','locked_pair','hybrid_ignore_partial')}))
 assert max(errors)<1e-8
 report.update(max_abs_loss_error=float(max(errors)),n_checked=len(errors),between_target_sets={a+'_'+b:len(allsets[a]&allsets[b]) for a,b in itertools.combinations(FILES,2)})
 save(out/'audit.json',report);table(out/'exact_matches.csv',sens)
if __name__=='__main__':
 p=argparse.ArgumentParser()
 p.add_argument('--cache',type=Path,default=Path('cache'))
 p.add_argument('--plans',type=Path,default=Path('frozen'))
 p.add_argument('--out',type=Path,default=Path('results'))
 p.add_argument('--download',action='store_true')
 a=p.parse_args()
 run_audit(a.cache,a.plans,a.out,a.download)
