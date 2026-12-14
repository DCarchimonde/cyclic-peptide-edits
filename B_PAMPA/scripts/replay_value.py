"""Rebuild value analyses away from the archived records. Requires B_PAMPA caches."""
from pathlib import Path
import argparse,hashlib,os,subprocess,sys,shutil
from concurrent.futures import ThreadPoolExecutor

ROOT=Path(__file__).resolve().parents[1]
FROZEN=ROOT/'results/value'
def digest(f):
    m=f.read_bytes()
    return hashlib.sha256(m if f.suffix=='.pdf' else m.replace(b'\r\n',b'\n')).hexdigest()

def verify():
    rows=(ROOT/'value.sha256').read_text().splitlines()
    for t in rows:
        sha,name=t.split('  ',1)
        if digest(ROOT/name)!=sha:raise ValueError(name)
    print('VALUE_MANIFEST_OK',len(rows))

def run(args):
    out=args.run.resolve();out.mkdir(parents=True,exist_ok=False)
    cache=args.cache.resolve()
    logs=out/'logs';logs.mkdir()
    env={**os.environ,'PYTHONDONTWRITEBYTECODE':'1','OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1',
         'MKL_NUM_THREADS':'1','PYTHONUTF8':'1','PYTHONPATH':str(ROOT/'scripts')}
    python=sys.executable
    flag=['--download'] if args.download else []
    def job(name,where,*params):
        path=logs/(name+'.log')
        with path.open('wb') as f:
            subprocess.run([python,'scripts/'+name+'.py','--out',out/where,*params],
                           cwd=ROOT,env=env,check=True,stdout=f,stderr=subprocess.STDOUT)
        print('REBUILT',name,flush=True)
    def prior():
        job('free_prior','prior')
        job('check_free_prior','prior/check.json','--source',out/'prior')
    def scale():
        job('batch_scale','scale');job('partial_scale','scale')
        job('check_scale','scale/check_scale.json','--source',out/'scale')
    def amlb():
        job('amlb_transfer','amlb','--cache',cache/'amlb',*flag)
        job('check_amlb','amlb','--cache',cache/'amlb')
    def cpmp():job('cpmp_transfer','cpmp','--cache',cache/'cpmp',*flag)
    def solv():
        job('freesolv_transfer','freesolv','--cache',cache/'freesolv',*flag)
        job('check_freesolv','freesolv','--cache',cache/'freesolv','--destination',out/'freesolv/supplement.csv')
    def theory():
        job('shared_minimax','theory');job('shared_minimax_replay','theory')
        job('verify_shared_minimax','theory')
        shutil.copyfile(logs/'verify_shared_minimax.log',out/'theory/verification.json')
    with ThreadPoolExecutor(args.workers) as pool:
        todo=[pool.submit(t) for t in (prior,amlb,scale,lambda:job('paired_uncertainty','robust'),
             lambda:job('decision_baselines','baselines'),theory,solv,cpmp)]
        todo[0].result();todo[1].result()
        pred=out/'prior/predictions.csv'
        todo.extend([pool.submit(job,'budget_joint','budget','--amlb',cache/'amlb','--prior',pred),
                     pool.submit(job,'direct_guarantee','protected','--prior',pred)])
        for x in todo:x.result()
    job('check_budget','budget/validation.json','--source',out)
    job('value_costs','costs','--source',out)
    subprocess.run([python,'-m','unittest','discover','-s','tests','-p','test_sealed_policy.py'],
                   cwd=ROOT,env=env,check=True)
    diff=[];n=0
    for sub in ('prior','scale','baselines','robust','amlb','cpmp','freesolv','budget','costs','protected','theory'):
        src=FROZEN/sub if sub!='theory' else ROOT/'results/shared_minimax'
        for file in sorted(src.glob('*')):
            if file.suffix not in ('.csv','.json'):continue
            n+=1
            other=out/sub/file.name
            if not other.is_file() or digest(other)!=digest(file):diff.append(str(other.relative_to(out)))
    print('REPLAY',n,'files, differences',diff)
    if diff:raise ValueError('Inspect platform-dependent differences before interpreting results.')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--run',type=Path,help='Fresh directory. Omit for manifest-only verification.')
    p.add_argument('--cache',type=Path,default=ROOT/'cache/value')
    p.add_argument('--download',action='store_true')
    p.add_argument('--workers',type=int,default=2)
    args=p.parse_args()
    if not __debug__:raise RuntimeError('Enable assertions.')
    if args.run is None:verify()
    else:run(args)
