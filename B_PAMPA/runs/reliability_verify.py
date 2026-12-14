"""Replay all B114 variants using the final source. Run from the B_PAMPA folder."""
from dataclasses import replace
from hashlib import sha256
from pathlib import Path
import sys
import json
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import design_benchmark as bench
import reliability_design as rd
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
ROOT=Path('results/reliability_design')
PHASES=[('',rd.PRIMARY,rd.build),('magnitude',rd.MAGNITUDE,rd.build_magnitude),
        ('second',rd.SECOND,rd.build_second),('angular',rd.GATE,rd.build_gate),
        ('leading',rd.LOCAL,rd.build_local)]
def verify():
    work,truth=bench.tasks()
    entries={}
    for relative,primary,builder in PHASES:
        path=ROOT/relative
        expected=json.loads((path/'schedules.json').read_text())
        status=json.loads((path/'status.json').read_text())
        plan=json.loads((path/'plan.json').read_text())
        if plan['primary']!=primary or any(bench.digest(path/k)!=v for k,v in status['sha256_lf'].items()):
            raise ValueError('Missing or changed archive')
        frozen=[]
        for i,(task,ids) in enumerate(work):
            src=work[1-i][0]
            donor=replace(src,frame=src.frame[bench.ss.STRUCTURE].copy(),y=truth[1-i].copy())
            trial=replace(task,other=None if primary==rd.LOCAL else donor)
            trial.frame=trial.frame[bench.ss.STRUCTURE].copy()
            plans=bench.check(task,ids,builder(trial))
            checks={k:sha256(v.astype('<i4').tobytes()).hexdigest() for k,v in plans.items()}
            if expected[task.name]!=checks:
                raise ValueError('Schedule changed')
            frozen.append(plans)
        records={k:[] for k in ('means','comparisons','protocols','replay')}
        for i,(task,ids) in enumerate(work):
            bench.summarise(task,frozen[i],truth[i],primary,records)
        for k,rows in records.items():
            if pd.DataFrame(rows).to_csv(index=False,lineterminator='\n')!=(path/(k+'.csv')).read_text():
                raise ValueError('Readout changed')
        entries[primary]=dict(method_study_schedules=sum(map(len,frozen)),readouts={k:len(v) for k,v in records.items()},
                              protocol_rule_passed=status['primary_passed'])
        print('verified',primary,entries[primary],flush=True)
    import geometric_design as geo
    report=dict(status='OK',verification='Checked all schedule hashes with prediction columns removed. Reproduced every CSV exactly. Verified saved status hashes.',
                files={Path(f).name:bench.digest(f) for f in (rd.__file__,geo.__file__,bench.__file__,__file__)},phases=entries)
    bench.save(ROOT/'verification.json',report)
with threadpool_limits(limits=1):
    verify()
