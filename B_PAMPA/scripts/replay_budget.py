"""Offline audits, plus optional same-environment numerical replay of the source analyses."""
from pathlib import Path
import argparse,hashlib,sys,os,subprocess
from concurrent.futures import ThreadPoolExecutor
ROOT=Path(__file__).resolve().parents[1]
C=ROOT/'results/closure'
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONUTF8='1',PYTHONDONTWRITEBYTECODE='1')
def hashed(f):
    data=f.read_bytes()
    if f.suffix.lower()!='.pdf': data=data.replace(b'\r\n',b'\n')
    return hashlib.sha256(data).hexdigest()
def sources(download,cooper):
    import replay_external,macro_inventory,formula_cooper
    from urllib.request import urlopen
    replay_external.sources(download)
    macro_inventory.fetch(ROOT/'cache/jm1c02090_si_001.csv',download)
    if not cooper.exists() and download:
        with urlopen(formula_cooper.URL,timeout=180) as r:
            data=r.read(50_000_000)
        if hashlib.sha256(data).hexdigest()!=formula_cooper.PDF:
            raise ValueError('Unexpected Cooper supplement')
        cooper.parent.mkdir(exist_ok=True,parents=True)
        with cooper.open('xb') as f:
            f.write(data)
    if not cooper.is_file() or hashlib.sha256(cooper.read_bytes()).hexdigest()!=formula_cooper.PDF:
        raise ValueError('Restore Cooper supplement from '+formula_cooper.URL)
    print('Input matches Rzepiela and Cooper',flush=True)

def run(out,full,cooper,download):
    out=out.resolve()
    out.mkdir(exist_ok=False,parents=True)
    def task(name,*args):
        script=name if isinstance(name,Path) else ROOT/'scripts'/(name+'.py')
        with (out/(script.stem+'.log')).open('w') as f:
            subprocess.run([sys.executable,'-B',script,*args],stdout=f,stderr=subprocess.STDOUT,env=env,cwd=ROOT,check=True)
        print('PASS',script.stem,flush=True)
    def compare(folder,dest):
        count=0
        for f in sorted(folder.iterdir()):
            if f.is_file() and f.suffix in ('.json','.csv'):
                if hashed(f)!=hashed(dest/f.name): raise ValueError('Numerical output differs: '+str(f))
                count+=1
        assert count>0
        return count
    if (ROOT/'budget.sha256').exists():
        pins=(ROOT/'budget.sha256').read_text().splitlines()
        for line in pins:
            h,path=line.split('  ',1)
            if hashed(ROOT/path)!=h:raise ValueError('Digest drift: '+path)
        print('Hashes',len(pins),flush=True)
    if full: sources(download,cooper)
    audit=C/'source_audit'
    task(audit/'replay.py','--out',out/'ly')
    task(audit/'uncertainty.py','--out',out/'ly')
    task(audit/'check_witness.py')
    task(C/'strict_pricing/check.py',*(['--root',ROOT] if full else []))
    task(C/'strict_pricing/repeat_bound.py','--out',out/'bound')
    task('verify_shared_budget')
    task('macro_lottery')
    task('protected_sensitivity','--out',out/'sensitivity')
    task('verify_protection','--out',out/'protection')
    n=sum(compare(out/k,d) for k,d in [('ly',audit/'results'),('bound',C/'strict_pricing/bounds'),('sensitivity',C/'sensitivity'),('protection',C/'protection')])
    if full:
        f=out/'formula'
        f.mkdir()
        task('formula_screen','--metadata',f/'metadata.csv','--roster',ROOT/'results/value/formula/formula_authors.csv','--audit',f/'screen.csv')
        task('macro_inventory','--formula',f/'metadata.csv','--out',out/'inv')
        assert hashed(out/'inv/inventory.json')==hashed(C/'macro/inventory.json')
        task('macro_plans','--inputs',out/'inv','--out',out/'plans')
        n+=compare(out/'plans',C/'macro')
        task('macro_score','--out',out/'scored')
        n+=compare(out/'scored',C/'macro/scored')
        task('verify_macro','--scored',out/'scored')
        task('formula_outcomes','--metadata',f/'metadata.csv','--outcomes',f/'outcomes.csv','--audit',f/'units.json')
        def other():
            task('formula_random','--outcomes',f/'outcomes.csv','--out',out/'random')
            task('verify_formula_random','--outcomes',f/'outcomes.csv','--results',out/'random','--out',out/'random/independent.json')
            task('formula_protection','--archive',ROOT/'results/value/formula','--outcomes',f/'outcomes.csv','--out',out/'protection')
            task('check_protection','--archive',ROOT/'results/value/formula','--formula',f/'outcomes.csv','--out',out/'protection')
            task('balanced_panels','--archive',ROOT/'results','--formula',f/'outcomes.csv','--macro',ROOT/'cache/jm1c02090_si_001.csv','--out',out/'protection')
            task('shared_budget','--out',out/'overlap')
            task('verify_shared_budget','--base',out/'overlap')
            return sum(compare(out/d,C/d) for d in ['random','overlap','protection'])-2
        def extra(k,d):
            task('macro_'+k,*(['--inputs',out/'inv'] if k!='grid' else []),'--out',out/d)
            return compare(out/d,C/'macro'/d)
        with ThreadPoolExecutor(3) as p:
            tasks=[p.submit(other)]+[p.submit(extra,k,d) for k,d in [('integration','integration'),('dependence','dependence'),('controls','anchor'),('flat','flat'),('zero','zero'),('grid','grid')]]
            n+=sum(t.result() for t in tasks)
        task('repeat_transfer','--pdf',cooper,'--out',out/'repeat')
        n+=compare(out/'repeat',C/'repeat')
    print('BUDGET_REPLAY_OK',n,'distinct machine outputs matched, full =',full)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    a=argparse.ArgumentParser()
    a.add_argument('--out',type=Path,required=True)
    a.add_argument('--full',action='store_true')
    a.add_argument('--download',action='store_true',help='With --full fetch missing pinned inputs')
    a.add_argument('--cooper',type=Path,default=ROOT/'cache/ja6c01490_si_001.pdf')
    args=a.parse_args()
    if args.download and not args.full:a.error('Use --download only with --full')
    run(args.out,args.full,args.cooper.resolve(),args.download)
