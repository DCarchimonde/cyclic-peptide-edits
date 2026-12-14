"""Reconstruct new formula study, preserving the original order of disclosure."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess,sys,os,argparse
from replay_value import ROOT,FROZEN,digest

def main(out):
    out=out.resolve()
    out.mkdir(parents=True,exist_ok=False)
    x=out/'formula'
    w=x/'work';w.mkdir(parents=True)
    r=out/'formula_ref'
    z=x/'results';z.mkdir()
    m=w/'metadata.csv';y=w/'outcomes.csv';lock=x/'frozen'
    env={**os.environ,'OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1','MKL_NUM_THREADS':'1',
         'PYTHONUTF8':'1','PYTHONDONTWRITEBYTECODE':'1','PYTHONPATH':str(ROOT/'scripts')}
    def run(name,*params):
        with (w/(name+'.log')).open('ab') as h:
            subprocess.run([sys.executable,'scripts/'+name+'.py',*params],stdout=h,stderr=subprocess.STDOUT,
                           cwd=ROOT,env=env,check=True)
        print('DONE',name,*[v for v in params if v in ('score','lock','freeze')],flush=True)
    def compare(files):
        for f in files:
            if digest(out/f)!=digest(FROZEN/f):raise ValueError(f)
    run('formula_screen','--metadata',m,'--roster',FROZEN/'formula/formula_authors.csv','--audit',z/'screen.csv')
    with ThreadPoolExecutor(3) as pool:
        tasks=[pool.submit(run,'formula_decision','freeze','--metadata',m,'--out',lock)]
        for n in ('formula_ref','formula_ivr'):run(n,'--stage','lock','--metadata',m,'--out',r)
        for q in tasks:q.result()
    compare(['formula/frozen/'+n for n in ('plans.csv','manifest.csv','lock.json')]+
            ['formula_ref/'+n for n in ('orders.csv','ivr_orders.csv','lock.json')])
    print('Six lock files reproduced before extraction',flush=True)
    run('formula_outcomes','--metadata',m,'--outcomes',y,'--audit',z/'units.json')
    def direct():
        run('formula_decision','score','--outcomes',y,'--frozen',lock,'--out',z)
        for name in ['formula_ties','formula_source_checks']:run(name,'--metadata',m,'--outcomes',y,'--frozen',lock,'--results',z)
    def panels():
        for n in ('formula_ref','score_formula_ivr'):
            run(n,'--stage','score','--metadata',m,'--outcomes',y,'--out',r)
        run('formula_subsets','--out',r)
        run('check_formula_ref','--metadata',m,'--outcomes',y,'--out',r)
    with ThreadPoolExecutor(2) as pool:
        tasks=[pool.submit(f) for f in (direct,panels)]
        for q in tasks:q.result()
    run('formula_matched','--metadata',m,'--outcomes',y,'--archive',out,'--out',out/'matched')
    files=[f.relative_to(FROZEN) for sub in ('formula/frozen','formula/results','formula_ref','matched')
           for f in sorted((FROZEN/sub).iterdir()) if f.suffix in ('.json','.csv','.sha256') and not f.name.startswith('cooper')]
    compare(files)
    print('FORMULA_REPLAY_OK',len(files))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',type=Path,required=True)
    if not __debug__:raise RuntimeError('Enable assertions')
    main(p.parse_args().out)
