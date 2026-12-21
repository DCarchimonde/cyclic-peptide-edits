"""Run with python -B reproduce.py [--plan | --raw]. All rebuilding happens in a temporary copy."""
from pathlib import Path
import argparse, tempfile, shutil, subprocess, sys, os, csv, hashlib, math
D=Path(__file__).resolve().parent
assert __debug__,'Run with checks enabled (no -O)'
opts=argparse.ArgumentParser(description=__doc__)
mode=opts.add_mutually_exclusive_group()
mode.add_argument('--raw',action='store_true',help='Start with locally downloaded raw files and repeat the fits, decisions and scores.')
mode.add_argument('--plan',action='store_true',help='Rebuild all lists from the saved forecasts and out-of-fold samples, offline.')
args=opts.parse_args()
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONUTF8='1')
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def check(path):
 for row in path.read_text(encoding='utf8').splitlines():
  h,f=row.split('  ',1)
  assert digest(path.parent/f)==h,f
 print('Verified',path.name,flush=True)
def run(s):
 print('+',s,flush=True)
 subprocess.run([sys.executable,'-B',*s.split()],cwd=T,check=True)
def compare(p,q):
 if digest(p)==digest(q):return
 with p.open(encoding='utf8',newline='') as f,q.open(encoding='utf8',newline='') as g:
  for i,(a,b) in enumerate(zip(csv.reader(f),csv.reader(g),strict=True)):
   for x,y in zip(a,b,strict=True):
    if x!=y:assert math.isclose(float(x),float(y),abs_tol=2e-11,rel_tol=2e-11),(p,i,x,y)
assert digest(D/'BEFORE_EVALUATION.sha256')=='3591cab29361c98b349ca17e8565db9af00cd7bac6aa852c666b730984ce6308'
check(D/'BEFORE_EVALUATION.sha256')
check(D/'external/EXTERNAL.sha256')
with tempfile.TemporaryDirectory() as tmp:
 T=Path(tmp)/'replay'
 T.mkdir()
 for f in ['src','bench','Validation','external','checks','ki_source']:
  shutil.copytree(D/f,T/f)
 for f in ['PROTOCOL.md','BEFORE_EVALUATION.sha256','SOURCE_LOCK.md']:
  shutil.copy2(D/f,T/f)
 run('checks/independent13.py')
 run('external/verify_assays.py')
 if args.raw:
  check(T/'ki_source/ki_SHA256SUMS.txt')
  for sub in ['Validation/inputs','bench/input','bench/development']:
   for p in (T/sub).glob('*.json'):p.unlink()
  run('Validation/src/prepare.py')
  run('external/roster.py')
  run('src/datasets.py')
 if args.raw or args.plan:
  for p in (T/'bench/plans').glob('*.json'):p.unlink()
  run('src/planner.py')
  # Normalize only generated JSON line endings on Windows, and only to the exact archived bytes.
  for row in (T/'BEFORE_EVALUATION.sha256').read_text().splitlines():
   h,f=row.split('  ',1);file=T/f
   if f.startswith('bench/') and f.endswith('.json') and digest(file)!=h:
    data=file.read_bytes().replace(b'\r\n',b'\n')
    if hashlib.sha256(data).hexdigest()==h:file.write_bytes(data)
  check(T/'BEFORE_EVALUATION.sha256')
 run('src/evaluate.py '+('--raw' if args.raw else '--offline')+' out')
 for p in sorted((T/'out/summary').glob('*.csv')):compare(p,D/'bench/summary'/p.name)
 assert len(list((T/'out/summary').glob('*.csv')))==4
 if args.raw:
  for p in (T/'out/losses').glob('*.csv'):compare(p,D/'bench/losses'/p.name)
  assert len(list((T/'out/losses').glob('*.csv')))==29
 print('PASS', 'refit plus raw evaluation' if args.raw else 'offline with planning' if args.plan else 'offline score replay', '29 panels, 290 policies. All four statistical summary files agree.')
