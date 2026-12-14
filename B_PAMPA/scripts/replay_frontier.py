"""Recheck the tracked study, or recompute all numerical tables into a new directory."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import os
from pathlib import Path
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[1]
FROZEN=ROOT/'results'/'frontier'

def digest(f):
    b=f.read_bytes()
    if f.suffix!='.pdf':b=b.replace(b'\r\n',b'\n')
    return sha256(b).hexdigest()

def verify():
    rows=(ROOT/'frontier.sha256').read_text('utf-8').splitlines()
    for row in rows:
        expected,name=row.split('  ',1)
        if digest(ROOT/name)!=expected:raise ValueError(name)
    print(f'FRONTIER_MANIFEST_OK files={len(rows)}')

def run(output,workers):
    output.mkdir(exist_ok=False,parents=True)
    logs=output/'logs'
    logs.mkdir()
    # Each job validates published intermediates as inputs. Regenerated intermediates
    # are themselves checked against those inputs. No archived table is overwritten.
    jobs=[
      ('frontier_development','development',[]),('publication_replay','events',[]),
      ('calendar_margins','margins',[]),('frontier_external','transfer',[]),
      ('uniform_geometry','geometry',[]),('randomized_contrast','randomized',[]),
      ('capped_reference','cap',[]),('relative_checks','relative_checks.json',[]),
      ('bias_ceiling','calibration/ceiling.csv',[]),('orthogonal_frontier','orthogonal',[]),('verify_frontier','verification.json',[]),
      ('count_resolution','resolution',[]),('shrinkage_oracle','oracle',['--check-raw']),
      ('monotone_transfer','calibration',['train'])]
    def job(task):
        program,where,args=task
        env={**os.environ,'PYTHONDONTWRITEBYTECODE':'1','OMP_NUM_THREADS':'1',
             'MKL_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1','PYTHONUTF8':'1'}
        name=program+('_'+args[0] if program=='monotone_transfer' else '')
        with (logs/(name+'.log')).open('wb') as fp:
            subprocess.run([sys.executable,str(ROOT/'scripts'/(program+'.py')),*args,'--out',str(output/where)],
                      env=env,cwd=ROOT,stdout=fp,stderr=subprocess.STDOUT,check=True)
        print('RECOMPUTED',name,flush=True)
    if workers<1:raise ValueError('workers')
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(job,jobs))
        list(pool.map(job,[('check_randomized_contrast','randomized/crosscheck.json',
                 ['--source',str(output/'randomized')]),('monotone_transfer','calibration',['transfer'])]))
    expected={x.relative_to(FROZEN) for x in FROZEN.rglob('*') if x.suffix in ['.csv','.json']}
    actual={x.relative_to(output) for x in output.rglob('*') if x.suffix in ['.csv','.json']}
    if expected!=actual:raise ValueError('inventory',sorted(expected^actual))
    diff=[]
    for name in sorted(actual):
        if digest(output/name)!=digest(FROZEN/name):diff.append(str(name))
    if diff:raise ValueError('byte discrepancies, inspect precision and platform',diff)
    print('FRONTIER_REPLAY_OK jobs=16 matched_tables='+str(len(actual)))

if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--verify',action='store_true',help='Verify distribution hashes offline')
    p.add_argument('--out',type=Path,help='New output directory, cached source files required')
    p.add_argument('--workers',type=int,default=1)
    a=p.parse_args()
    if not (a.out or a.verify):p.error('Use --verify or --out')
    if not __debug__ or os.environ.get('PYTHONOPTIMIZE'):raise ValueError('enable Python assertions')
    if a.verify:verify()
    if a.out:run(a.out.resolve(),a.workers)
