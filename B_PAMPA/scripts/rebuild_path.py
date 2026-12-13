"""Recreate B93–B96 in isolation from the four frozen input tables and archived B68 summaries."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pandas as pd
import choice_orders as choice
import exchange_orders as exchange
import policy_audit as policy
import pilot_orders as pilot
import pilot_value
import transport_search
import transport_moments
import transport_orders as transport
import transport_readout
import path_orders as design
import path_search
import path_readout
import path_audit
import support_design as base
import coverage_challenge as split


def stage(out):
    out.mkdir(exist_ok=True,parents=True)
    if any(out.iterdir()):
        raise ValueError('Choose a fresh output directory')
    scripts=out/'scripts'
    scripts.mkdir()
    for p in Path(__file__).resolve().parent.glob('*.py'):
        shutil.copyfile(p,scripts/p.name)
    inputs=[*base.ARCHIVE,'pilot_review/pilot_effects.csv','transport_review/transport_effects.csv']
    for name in inputs:
        dest=out/'results'/name
        dest.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(base.ROOT/name,dest)
    reports=out/'runs'/'policy-experiment_archive'
    reports.mkdir(parents=True)
    for key,pin in policy.PINS.items():
        folder='policy_review' if key=='policy_effects.csv' else 'rebuild_inputs'
        data=(base.ROOT/folder/key).read_bytes()
        if not policy.matches(data,pin):
            raise ValueError('Different B68 report '+key)
        (reports/key).write_bytes(data)


def pinned(path,pin):
    raw=path.read_bytes().replace(b'\r\n',b'\n').replace(b'\n',b'\r\n')
    if hashlib.sha256(raw).hexdigest()!=pin:
        raise ValueError('Windows and rebuilt schedules differ in '+path.name)
    return pin


def rebuild(out,threads):
    if base.ROOT.resolve()!=out/'results':
        raise ValueError('Rebuild requires an isolated workspace')
    runs=out/'runs'
    b55,b63,b80,b88,b93=[runs/(s+'-experiment_rebuild') for s in
                         ('choice','exchange','pilot','transport','path')]
    for p in (b55,b63,b80,b88,b93):
        p.mkdir()
    record={}
    def run(module,folder):
        status=module.main(folder,threads)
        if status.get('status')!='OK':
            raise ArithmeticError('Check '+module.__name__)
        record[module.__name__]=status
        split.write(out/'replay_progress.json',record)
    run(choice,b55)
    record['B55_crlf']=pinned(b55/choice.FROZEN,exchange.OLD_SHA)
    run(exchange,b63)
    record['B63_crlf']=pinned(b63/exchange.FROZEN,policy.feat.PIN)
    run(pilot_value,b80)
    run(pilot,b80)
    record['B80_crlf']=pinned(b80/pilot.FROZEN,transport.PIN)
    # B88 expects B80's original byte stream. Preserve the local output and
    # put its exact Windows serialization in a separate input directory.
    other=runs/'pilot-experiment_windows'
    other.mkdir()
    raw=(b80/pilot.FROZEN).read_bytes().replace(b'\r\n',b'\n')
    (other/pilot.FROZEN).write_bytes(raw.replace(b'\n',b'\r\n'))
    for mod in (transport_search,transport_moments,transport,transport_readout):
        run(mod,b88)
    record['B88_crlf']=pinned(b88/transport.FROZEN,design.PIN)
    ref=base.ROOT/'transport_review/transport_effects.csv'
    current=b88/'transport_effects.csv'
    pd.testing.assert_frame_equal(pd.read_csv(ref),pd.read_csv(current),rtol=0,atol=1e-10)
    record['B89_effects_lf']=hashlib.sha256(current.read_bytes().replace(b'\r\n',b'\n')).hexdigest()
    record['B87_status']=split.sha(b88/'moment_status.json')
    for mod in (path_search,design,path_readout,path_audit):
        run(mod,b93)
    split.write(out/'rebuild.json',record)
    print('B_REBUILD_OK B55 B63 B80 B88 matched, B89 B95 B96 replayed',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--threads',type=int,default=1)
    p.add_argument('--staged',action='store_true',help=argparse.SUPPRESS)
    args=p.parse_args()
    if args.threads<1:
        p.error('Use a positive thread count')
    out=args.out.resolve()
    if args.staged:
        rebuild(out,args.threads)
    else:
        stage(out)
        env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
        subprocess.run([sys.executable,'-X','utf8','-u',str(out/'scripts'/Path(__file__).name),
                        '--out',str(out),'--threads',str(args.threads),'--staged'],cwd=out,env=env,check=True)
