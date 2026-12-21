"""R13 erratum. Re-execute the archived document sensitivity on the complete forecast support, in a disposable copy."""
from pathlib import Path
import tempfile,shutil,sys,subprocess,os
root=Path(__file__).resolve().parents[2];r=root/'R13'
assert __debug__
with tempfile.TemporaryDirectory() as dest:
 d=Path(dest)/'R13'
 shutil.copytree(r,d)
 f=d/'checks/reopt.py'
 old='max(z.max() for z in ref)'
 new='max(z[:,0].max() for z in samples)'
 s=f.read_text()
 assert s.count(old)==1
 f.write_text(s.replace(old,new))
 subprocess.run([sys.executable,'-B','checks/reopt.py'],cwd=d,check=True)
 assert (d/'checks/reopt_draws.csv').read_bytes()==(r/'checks/reopt_draws.csv').read_bytes()
 print('PASS. Recomputed full-support guard, 10,000 draws plus original, scored output byte-identical.')
