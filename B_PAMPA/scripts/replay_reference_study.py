"""Replay the primary study and compare recomputed results to the Git snapshot."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
from urllib.request import Request,urlopen
from urllib.error import URLError

ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT/'results'
ENV={**os.environ,**{k:'1' for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS')}}
ENV.update(PYTHONDONTWRITEBYTECODE='1',PYTHONUTF8='1')

def norm(p):
    return p.read_bytes().replace(b'\r\n',b'\n')

def get(path,url,expected,limit):
    if path.is_file():
        if sha256(path.read_bytes()).hexdigest()!=expected:raise ValueError(f'Unexpected local file {path}')
        return
    path.parent.mkdir(parents=True,exist_ok=True)
    for attempt in range(3):
        try:
            with urlopen(Request(url,headers={'User-Agent':'reference-allocation-replay/1.0'}),timeout=90) as response:
                data=response.read(limit+1)
            if len(data)>limit or sha256(data).hexdigest()!=expected:raise ValueError(f'Hash mismatch for {url}')
            with path.open('xb') as stream:stream.write(data)
            return
        except URLError:
            if attempt==2:raise

def public_inputs():
    from audit_lexact import URL,HASH
    from public_source_recheck import FILES
    import npmmp_screen as npm
    out=ROOT/'cache/reference_study/thesis.pdf'
    get(npm.MANUAL,npm.URL,HASH['pampa'],3_000_000)
    get(ROOT/'data/raw/litefold_pampa.jsonl',*FILES['litefold.jsonl'],60*1024*1024)
    get(out,URL,HASH['pdf'],150_000_000)
    return out

def check():
    manifest=ROOT/'reference-study.sha256'
    if not manifest.is_file():raise FileNotFoundError(manifest)
    rows=manifest.read_text(encoding='utf-8').splitlines()
    for row in rows:
        ref,name=row.split('  ',1)
        path=ROOT/name
        payload=path.read_bytes() if name.endswith('.pdf') else norm(path)
        if sha256(payload).hexdigest()!=ref:raise ValueError(f'Changed archive member {name}')
    print('File checks passed',len(rows))

def run(dest,jobs,external):
    dest.mkdir(parents=True,exist_ok=False)
    tasks=[
        ('reliability_design/leading','reliability_design',['--phase','leading_exchange']),
        ('panel_allocation','check_panel_allocation',[]),
        ('radius_theorem','check_radius_theorem',[]),
        ('structure_strata','structure_strata',[]),
        ('protocol_generalization','protocol_generalization',[]),
        ('weight_ablation','weight_ablation',[])]
    if external:
        pdf=public_inputs()
        tasks.extend([('transfer_freeze','transfer_freeze',[]),
                      ('source_match','audit_lexact',['--root',str(ROOT),'--pdf',str(pdf)]),
                      ('reference_radius','reference_radius',[])])
    def single(spec):
        name,module,args=spec
        target=dest/name
        logfile=dest/(module+'.log')
        with logfile.open('w',encoding='utf-8') as f:
            subprocess.run([sys.executable,str(ROOT/'scripts'/(module+'.py')),*args,'--out',str(target)],
                           cwd=ROOT,env=ENV,stdout=f,stderr=subprocess.STDOUT,check=True)
        tables=[p for p in (BASE/name).iterdir() if p.suffix=='.csv' or p.name in ('schedules.json','lock.json')]
        if not tables:raise ValueError(name)
        changed=[p.name for p in tables if norm(p)!=norm(target/p.name)]
        if changed:raise ValueError(f'Exact replay diverged in {name}: {changed}. Inspect software and numerical libraries.')
        print('Replayed',name,len(tables),'archived files',flush=True)
        return name,len(tables)
    with ThreadPoolExecutor(max_workers=jobs) as workers:
        result=dict(workers.map(single,tasks))
    if external:
        name,n=single(('locked_transfer','score_locked_transfer',['--lock',str(dest/'transfer_freeze')]))
        result[name]=n
    (dest/'replay.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print('Exact results',sum(result.values()),flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,help='New output directory. Omit for file checks alone.')
    ap.add_argument('--external',action='store_true',help='Include public inputs and external scoring.')
    ap.add_argument('--jobs',type=int,default=1)
    a=ap.parse_args()
    check()
    if a.out:run(a.out.resolve(),a.jobs,a.external)
