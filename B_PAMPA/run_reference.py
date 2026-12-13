"""B93–B112 offline audit or recomputation. Run from the B_PAMPA checkout."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import mkdtemp
import time

ROOT = Path(__file__).resolve().parent
REPORT = ROOT/'results'
LOCK = REPORT/'reference_summary/files.sha256'
CORE = ('reference_context','signed_rank','state_ablation','pool_factorial')
TRANSFER = ('cross_study','query_heterogeneity','paired_omission','transfer_pools')
STEPS = ('rebuild_path','value_factorial','value_sampling','ring_context','ring_context_controls',
         'reference_stability','reference_stability_subsets','moment_decoder','moment_decoder_random',
         'contrast_precision','reference_context','expanded_census','signed_rank','pool_size',
         'prior_benchmark','state_ablation','pool_factorial','verify_reference_context')+TRANSFER
ALIASES = {'ring_context_controls':'ring_context','reference_stability_subsets':'reference_stability/subsets',
           'verify_reference_context':'context_check'}


def audit():
    rows = LOCK.read_text(encoding='utf-8').splitlines()
    names = set()
    for row in rows:
        digest, key = row.split('  ', 1)
        if key in names or not (ROOT/key).resolve().is_relative_to(ROOT):
            raise ValueError('Invalid manifest path')
        names.add(key)
        if hashlib.sha256((ROOT/key).read_bytes()).hexdigest()!=digest:
            raise ValueError('Changed or incomplete file '+key)
    for step in STEPS:
        if f'scripts/{step}.py' not in names:
            raise ValueError('Missing analysis code '+step)
    for key in ('reference_context','signed_rank','state_ablation','pool_size','prior_benchmark','pool_factorial')+TRANSFER:
        state=json.loads((REPORT/key/'status.json').read_bytes())
        if state['status']!='OK':
            raise ArithmeticError('Incomplete results for '+key)
    print(f'B_ARCHIVE_OK verified={len(names)}',flush=True)


def compare_csv(folder, step):
    import pandas as pd
    if step=='rebuild_path':
        dest=folder/'runs/path-experiment_rebuild'
        archived=REPORT/'path_review'
    else:
        dest=folder
        archived=REPORT/ALIASES.get(step,step)
    count=0
    for file in sorted(dest.glob('*.csv')):
        saved=archived/file.name
        if not saved.exists():
            raise FileNotFoundError(saved)
        if file.read_bytes()!=saved.read_bytes():
            pd.testing.assert_frame_equal(pd.read_csv(file),pd.read_csv(saved),rtol=0,atol=1e-9)
        count+=1
    if count==0 and step!='verify_reference_context':
        raise ArithmeticError('No result tables for '+step)
    return count


def run(suite, folder, threads, jobs=1):
    if folder is None:
        (ROOT/'runs').mkdir(exist_ok=True)
        folder=Path(mkdtemp(prefix='reference_',dir=ROOT/'runs'))
    else:
        folder=folder.resolve()
        folder.mkdir(parents=True,exist_ok=True)
        if any(folder.iterdir()):
            raise ValueError('Choose a fresh directory')
    steps={'core':CORE,'transfer':TRANSFER,'all':STEPS}[suite]
    notes={}
    env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',PYTHONUTF8='1',
             OPENBLAS_NUM_THREADS=str(threads),OMP_NUM_THREADS=str(threads))
    cache=folder/'rebuild_path/runs'
    def replay(step):
        target=folder/step
        cmd=[sys.executable,'-X','utf8','-u',str(ROOT/'scripts'/(step+'.py')),
             '--out',str(target),'--threads',str(threads)]
        if step in ('moment_decoder','moment_decoder_random','verify_reference_context'):
            cmd+=['--orders',str(cache/'choice-experiment_rebuild/choice_orders_local.json')]
        if step in ('moment_decoder','moment_decoder_random'):
            cmd+=['--moments',str(cache/'transport-experiment_rebuild')]
        start=time.monotonic()
        log=folder/(step+'.log')
        print(f'Running {step}   {log}',flush=True)
        with log.open('w',encoding='utf-8') as out:
            job=subprocess.run(cmd,env=env,cwd=ROOT,stdout=out,stderr=subprocess.STDOUT)
        if job.returncode:
            raise RuntimeError('Check '+str(log))
        n=compare_csv(target,step)
        return dict(tables=n,seconds=round(time.monotonic()-start,2))

    # Independent steps read immutable reference tables. Only three need the rebuilt caches.
    needs=('moment_decoder','moment_decoder_random','verify_reference_context')
    waiting=[step for step in steps if step in needs]
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        pending={pool.submit(replay,step):step for step in steps if step not in needs}
        while pending:
            task=next(as_completed(pending))
            step=pending.pop(task)
            notes[step]=task.result()
            if step=='rebuild_path':
                pending.update({pool.submit(replay,item):item for item in waiting})
            print(f'[{len(notes)}/{len(steps)}] completed {step}',flush=True)
            (folder/'replay.json').write_text(json.dumps(notes,indent=2)+'\n',encoding='utf-8')
    if set(notes)!=set(steps):
        raise AssertionError('Incomplete suite')
    print(f'B_REPLAY_OK stages={len(notes)} tables={sum(t["tables"] for t in notes.values())} output={folder}')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--suite',choices=('audit','core','transfer','all'),default='audit')
    p.add_argument('--out',type=Path)
    p.add_argument('--threads',type=int,default=1)
    p.add_argument('--jobs',type=int,default=1,help='Concurrent processes for independent steps')
    a=p.parse_args()
    if min(a.threads,a.jobs)<1:
        p.error('threads and jobs must be positive')
    audit()
    if a.suite!='audit':
        run(a.suite,a.out,a.threads,a.jobs)
