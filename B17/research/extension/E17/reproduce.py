"""Offline verification from the delivered second-stage archive. Nothing in the original directory is overwritten."""
from pathlib import Path
import tempfile,subprocess,sys,shutil,os,argparse,hashlib,csv,math
P=Path(__file__).resolve().parent
assert __debug__,'Do not run with -O'
def identical(a,b):
 if a.read_bytes()==b.read_bytes():return
 with a.open(encoding='utf-8-sig',newline='') as f,b.open(encoding='utf-8-sig',newline='') as g:
  for i,(x,y) in enumerate(zip(csv.reader(f),csv.reader(g),strict=True)):
   for s,t in zip(x,y,strict=True):
    if s!=t:assert math.isclose(float(s),float(t),rel_tol=5e-10,abs_tol=5e-11),(a,i,s,t)
if __name__=='__main__':
 a=argparse.ArgumentParser(description=__doc__);a.add_argument('--full',action='store_true',help='Rebuild the 7 new panels, acquisitions, ablations and scores. Requires earlier raw tables.');a.add_argument('--resample',action='store_true',help='Repeat all allocation bootstraps.');args=a.parse_args()
 env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONUTF8='1')
 with tempfile.TemporaryDirectory() as dst:
  root=Path(dst)
  for src in [P,P.parent/'R13']:shutil.copytree(src,root/src.name,ignore=shutil.ignore_patterns('__pycache__','capture','.git'))
  T=root/'E17'
  def run(cmd):
   print('>',cmd,flush=True)
   subprocess.run([sys.executable,'-B',*cmd.split()],cwd=T,env=env,check=True)
  run('m15/transfer/verify.py')
  run('m15/phys/fetch.py --offline')
  run('bridge/lock.py')
  if args.full:
   if not (root/'R13/Validation/raw/train.csv').is_file() or not (root/'R13/ki_source/ki').is_dir():raise FileNotFoundError('Download the earlier tables into R13 first. See README.md')
   for folder in ['new/input','new/development','new/plans','m15/prior_transfer','m17/plans','strict/input','strict/plans']:
    for f in (T/folder).glob('*.json'):f.unlink()
   run('m15/prepare_new.py')
   run('m15/transfer_model.py')
   run('m17/design17.py')
   run('bridge/strict_plan.py')
   # Old JSON writers may use CRLF on Windows. Permit only bytes matching the lock.
   for s in (T/'DECISIONS_BEFORE_NEW_SCORES.sha256').read_text().splitlines():
    sha,n=s.split('  ',1);f=T/n
    if f.suffix=='.json' and hashlib.sha256(f.read_bytes()).hexdigest()!=sha:
     val=f.read_bytes().replace(b'\r\n',b'\n')
     if hashlib.sha256(val).hexdigest()==sha:f.write_bytes(val)
   run('bridge/lock.py')
   run('m17/gibbon_check.py')
  run('bridge/score.py'+(' --raw' if args.full else ''))
  run('checks/audit.py'+(' --raw' if args.full else ''))
  run('m16/decompose.py --out m16/results')
  run('m16/decompose.py --bench new --out m16/new_results')
  run('m16/decompose.py --bench strict --out m16/strict_results')
  outputs=['bridge/*.csv','checks/slopes.csv','m16/*results/*.csv','m17/identity.csv']
  if args.resample or args.full:
   run('m14/ablation.py'+(' --raw' if args.full else ''))
   run('m14/extra.py --score')
   run('m14/extra.py --score --strict')
   outputs+=['m14/*.csv','m14/extra/*.csv','m14/extra/strict/*.csv']
  if args.full:outputs+=['new/losses/*.csv','strict/losses/*.csv','bridge/losses/*.csv']
  n=0
  for pattern in outputs:
   assert list(P.glob(pattern)),pattern
   for f in P.glob(pattern):
    identical(f,T/f.relative_to(P));n+=1
  print('PASS archived results agree:',n,'tables')
