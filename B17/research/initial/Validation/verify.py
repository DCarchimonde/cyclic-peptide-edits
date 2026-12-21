"""Read-only replay and optional full source reconstruction, always in temporary folders."""
from pathlib import Path
import os,sys,subprocess,json,hashlib,tempfile,shutil,argparse
if not __debug__:raise RuntimeError('Verification requires assertions (no -O).')
root=Path(__file__).resolve().parent
os.chdir(root)
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def run(script,*args,cwd=root,show=True):
    p=subprocess.run([sys.executable,'-B',str(script),*map(str,args)],cwd=cwd,text=True,
      stdout=subprocess.PIPE,check=True,env={**os.environ,'PYTHONUTF8':'1','OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1','MKL_NUM_THREADS':'1','MPLBACKEND':'Agg'})
    if show:print(p.stdout.strip()[-400:],flush=True)
    return p.stdout
def strict(a,b):
    paths=sorted(x.relative_to(a) for x in a.rglob('*') if x.is_file() and '__pycache__' not in str(x))
    assert paths and paths==sorted(x.relative_to(b) for x in b.rglob('*') if x.is_file() and '__pycache__' not in str(x)),(a,b)
    for q in paths:assert digest(a/q)==digest(b/q),q
def lock(fn):
    for l in Path(fn).read_text(encoding='utf-8').splitlines():
        h,p=l.split('  ',1)
        assert digest(p)==h,p
def inventory():
    old=set(Path('overlap/old.txt').read_text().splitlines())
    allkeys=[set(),set()];G=S=0; total=0
    for p in sorted(Path('inputs').glob('*.json')):
        a=json.loads(p.read_text());k=a['id'];g=a['targets'];keys={t for z in g for t in z['keys']}
        assert not old&keys
        assert all(set(z)=={'ids','keys','mu','K'} and 3<=len(z['ids'])<=8 for z in g)
        assert len(keys)==sum(len(z['ids']) for z in g)==a['products']
        train=set(a['train_ids']);cal={i for pair in a['calibration_ids'] for i in pair}
        assert not train&cal
        if a['file']=='biogen.csv':assert not (train|cal)&{i for t in g for i in t['ids']}
        if not k.endswith('_ET'):
            allkeys[int(k.startswith('Bio'))]|=keys;G+=len(g);S+=len(keys)
        for folder in ['frozen','extra']:
            b=json.loads((Path(folder)/p.name).read_text());assert b['groups']==[z['ids'] for z in g]
            for policy,m in b['policies'].items():
                total+=1
                assert abs(sum(x['weight'] for x in m)-1)<1e-8
                for x in m:
                    assert x['weight']>0 and len(x['sets'])==len(g)
                    assert sum(map(len,x['sets']))==(0 if policy=='initial' else 2*len(g))
                    for s,z in zip(x['sets'],g):
                        assert not s or (0 in s and min(s)==0 and len(s)==len(set(s))>=2 and max(s)<len(z['ids']))
    assert not allkeys[0]&allkeys[1] and (G,S,len(set.union(*allkeys)),total)==(484,2093,842,117)
    print('PASS  484 endpoint-groups, 2093 slots, 842 keys, 117 policy records, exact realized budgets.')
args=argparse.ArgumentParser()
args.add_argument('--design',action='store_true',help='Regenerate all frozen decisions and the threshold certificates on the reference platform.')
args.add_argument('--raw',action='store_true',help='Additionally refit and rescore from locally supplied sources.')
args.add_argument('--art',action='store_true',help='Regenerate vector figures and thumbnails in a temporary copy.')
args=args.parse_args()
assert digest('BEFORE_SCORES.sha256')=='27c02523c142cf49f99bd950a359e90d3f97edddda700f814f838b0ba921fd5a'
lock('BEFORE_SCORES.sha256')
if Path('MANIFEST.sha256').exists():lock('MANIFEST.sha256')
inventory()
run('overlap/verify.py')
run('checker/check.py')
run('toy/verify.py',show=False)
run('toy/solver_tests.py',show=False)
for name in ['check_extensions','check_contamination']:
    assert json.loads(run('prior/'+name+'.py',show=False))==json.loads(Path('prior/'+name+'.json').read_text())
print('PASS  mathematical checks and synthetic pricing games.',flush=True)
with tempfile.TemporaryDirectory() as d:
    tmp=Path(d)
    run('src/replay.py','offline',tmp/'rescore')
    if args.raw or args.design or args.art:
        for folder in ['src','overlap','inputs','frozen','extra','checker','results','figures','frontier']:
            shutil.copytree(folder,tmp/folder)
        shutil.copy('BEFORE_SCORES.sha256',tmp)
    if args.raw:
        assert Path('raw/test.csv').exists(),'Run python src/sources.py or place the three verified CSV files in raw/ first.'
        shutil.copytree('raw',tmp/'raw')
        shutil.rmtree(tmp/'inputs')
        run('src/prepare.py',cwd=tmp,show=False)
        strict(root/'inputs',tmp/'inputs')
        assert digest(tmp/'roster.json')==digest('roster.json')
        run('checker/check.py','--evaluate','--out',tmp/'audit',show=False)
        for n in ('audit.csv','intervals.csv'):assert digest(tmp/'audit'/n)==digest(Path('checker')/n)
        run('src/replay.py','raw',tmp/'scored')
        strict(root/'results',tmp/'scored')
        run('figures/export_x1.py',cwd=tmp,show=False)
        assert digest(tmp/'figures/x1_groups.csv')==digest('figures/x1_groups.csv')
        print('PASS  refit, two scoring paths and figure records from source CSV files.',flush=True)
    if args.design or args.raw:
        for folder in ('frozen','extra'):shutil.rmtree(tmp/folder)
        run('src/design.py',cwd=tmp,show=False)
        run('src/exposure.py',cwd=tmp,show=False)
        for folder in ('frozen','extra'):strict(root/folder,tmp/folder)
        run('frontier/critical.py',tmp/'limits',cwd=tmp,show=False)
        strict(root/'frontier/certificate',tmp/'limits')
        print('PASS  frozen plans, sensitivity plans and integer certificates are byte-identical.',flush=True)
    if args.art:
        (tmp/'art').mkdir()
        for n in ('x1','x2'):run('figures/'+n+'.py',cwd=tmp,show=False)
        strict(root/'art',tmp/'art')
        print('PASS  all plots reproduced byte for byte.')
print('VERIFIED')
