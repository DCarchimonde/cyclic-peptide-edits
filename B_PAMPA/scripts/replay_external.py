"""Reconstruct the multi-study experiment, retaining the published files read-only."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import os
from pathlib import Path
import subprocess
import sys
from urllib.request import Request, urlopen

ROOT = Path(__file__).resolve().parents[1]
PUB = ROOT/'results/multicentre'
MANIFEST = ROOT/'external-study.sha256'


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def verify():
    checks = MANIFEST.read_text(encoding='utf-8').splitlines()
    for line in checks:
        sha, name = line.split('  ', 1)
        if digest(ROOT/name) != sha:
            raise ValueError('Checksum mismatch in '+name)
    print('Verified',len(checks),'files',flush=True)


def sources(download):
    from public_source_recheck import FILES
    import external_menus as m
    from multicentre_score import XML, XML_HASH
    from recovered_query import AUTHOR, PIN
    pmc='https://pmc-oa-opendata.s3.amazonaws.com/'
    records={m.RAW:FILES['litefold.jsonl'],m.SWE:FILES['swe.csv'],
             ROOT/'cache/b60/PAMPA.csv':FILES['npmmp.csv'],
             m.LY:(pmc+'PMC10946398.1/jm3c02162_si_002.csv',m.LY_SHA),
             XML:(pmc+'PMC11348715.1/PMC11348715.1.xml',XML_HASH),
             AUTHOR:('https://acs.figshare.com/ndownloader/files/26619818',PIN)}
    for path,(url,sha) in records.items():
        if not path.exists() and download:
            urls=[url]
            if path==AUTHOR:
                urls+=['https://api.figshare.com/v2/file/download/26619818',
                       'https://ndownloader.figshare.com/files/26619818']
            for address in urls:
                try:
                    with urlopen(Request(address,headers={'User-Agent':'PAMPA-archive-audit/1.0'}),timeout=180) as f:
                        data=f.read(80_000_000)
                    if hashlib.sha256(data).hexdigest()!=sha:
                        print('Unmatched remote file',address,flush=True)
                        continue
                    path.parent.mkdir(parents=True, exist_ok=True)
                    with path.open('xb') as f:
                        f.write(data)
                    break
                except OSError as e:
                    print(address,e,flush=True)
        if not path.exists() or digest(path)!=sha:
            raise ValueError(f'Restore {path} using {url} with SHA-256 {sha}')
        print('Input matches',path.name,flush=True)


def run(out,workers,history):
    if out==PUB or PUB in out.parents or out.exists() and any(out.iterdir()):
        raise ValueError('Use a new or empty directory outside results/multicentre')
    out.mkdir(parents=True,exist_ok=True)
    jobs=[('reviewed_external','reviewed'),('replicate_multicentre','independent_reviewed.json'),
          ('recovered_query','recovered'),('minimax_certificate','minimax'),
          ('source_sensitivity','scenarios'),('chronological_external','calendar')]
    if history:
        jobs += [('multicentre_lock','lock'),('audit_exact_prefix','exact'),
                 ('multicentre_score','readout'),('multicentre_influence','influence'),
                 ('replicate_multicentre','independent.json')]
    def one(job):
        name,folder=job
        print('Running',folder,flush=True)
        cmd=[sys.executable,str(ROOT/'scripts'/(name+'.py')),'--out',str(out/folder)]
        if folder=='independent_reviewed.json':
            cmd.append('--reviewed')
        with (out/(folder+'.log')).open('w',encoding='utf-8') as log:
            subprocess.run(cmd,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',
                           OMP_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1',PYTHONUTF8='1'),
                           cwd=ROOT,stdout=log,stderr=log,check=True)
        target=out/folder
        files=[target] if target.is_file() else sorted(p for p in target.rglob('*') if p.is_file())
        if not files:
            raise ValueError('No result in '+folder)
        mismatches=[str(p.relative_to(out)) for p in files if digest(p)!=digest(PUB/p.relative_to(out))]
        print(folder,len(files),'files. Differences',mismatches,flush=True)
        return mismatches
    with ThreadPoolExecutor(max_workers=workers) as pool:
        differences=sum(pool.map(one,jobs),[])
    if differences:
        raise SystemExit('Byte differences. Inspect numerical tolerances, line endings and software versions. '+str(differences))
    print('EXTERNAL_REPLAY_OK',len(jobs),'jobs',flush=True)


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--out',type=Path,default=ROOT/'cache/replay_external')
    a.add_argument('--download',action='store_true',help='Retrieve missing pinned tables')
    a.add_argument('--history',action='store_true',help='Also rerun the superseded screening record')
    a.add_argument('--workers',type=int,default=1)
    a.add_argument('--verify',action='store_true',help='Only check the distributed files, no imports or downloads')
    args=a.parse_args()
    if args.verify:
        verify()
    else:
        if not __debug__:
            raise SystemExit('Run Python without -O so that assertions execute')
        sources(args.download)
        run(args.out.resolve(),args.workers,args.history)
