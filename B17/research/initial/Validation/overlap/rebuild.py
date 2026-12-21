"""Historical exclusion keys from the pre-existing B_PAMPA archive. No new study input."""
from pathlib import Path
import argparse,hashlib,sys,csv,json,io,functools,os
import openpyxl,rdkit
from rdkit import Chem,RDLogger
if not __debug__: raise RuntimeError('Do not disable assertions.')
ap=argparse.ArgumentParser()
ap.add_argument('old_B_PAMPA',type=Path)
ap.add_argument('out',type=Path)
a=ap.parse_args()
b=a.old_B_PAMPA.resolve(); out=a.out.resolve()
out.mkdir(exist_ok=True,parents=True)
src=b/'synthesis'; gen=src/'general'; adv=src/'advance'; runs=b/'runs'
sys.path.insert(0,str(gen/'bio'))
from lock_bio import DB,rowset,roster
from lock_site import aq
from historical import old,oldnames
from fit import names,more,load_src,check
sys.path.insert(0,str(b/'scripts'))
from thorpe_panels import build as thorpe
RDLogger.DisableLog('rdApp.*')
def js(path):return json.loads(path.read_text(encoding='utf-8'))
def save(path,q):path.write_bytes((json.dumps(q,indent=2,sort_keys=True)+'\n').encode('utf8'))
def digest(data):return hashlib.sha256(data).hexdigest()
def checksum(path):return digest(path.read_bytes())
def text_digest(s):return digest(s.encode('utf8'))
def readcol(f,col):
    with f.open(encoding='utf-8-sig',newline='') as h:return [r[col] for r in csv.DictReader(h)]
@functools.lru_cache(None)
def key(sm):
    if not sm:return None
    m=Chem.MolFromSmiles(sm)
    return Chem.MolToSmiles(m,isomericSmiles=False) if m and m.GetNumAtoms() else None
summary=[];workspace=set();sources={}
def record(label,seq,*,canonical=False):
    strings=list(seq)
    keys=[s if canonical else key(s) for s in strings]
    c={s for s in keys if s}
    summary.append(dict(source=label,entries=len(keys),unparsed_or_empty=len(keys)-sum(bool(k) for k in keys),
                        distinct=len(c),added=len(c-workspace),keys_sha256=digest(encode(c))))
    workspace.update(c)
    print(label,len(c),len(workspace),flush=True)
    return c
def encode(c):return ''.join(k+'\n' for k in sorted({text_digest(s) for s in c})).encode('ascii')
def use(p,sha=None):
    h=checksum(p);sources[str(p.relative_to(b))]=h
    if sha:assert sha==h,p
    return p
def rows_from_indices(f,table,idx):
    return [table[i] for g in js(use(f)) for i in g[idx]]
# Guard the rebuild from implicit downloads by requiring every input locally.
external=runs/'adv';rc=runs/'retention';tc=src/'transfer/cache'
for f in (external/'Datasets.xlsx',external/'chemicals-1.5.2-py3-none-any.whl',external/'aq_orig.csv',
          tc/'brad1503990.xlsx',tc/'esol',tc/'lipo'):use(f)
check(external)
seal=js(src/'retention/frozen/seal.json')['source']
for s in oldnames:
    if s.isdigit():
        fname=s+'_rtdata_isomeric_success.tsv'
        use(rc/fname,seal[fname])
    use(src/('retention' if s.isdigit() else 'transfer')/'frozen'/f'{s}.json')
    menu,st,_,_=old(s,rc,tc)
    keys=record('S13/S14 '+s,(st[i] for g in menu for i in g['first']))
    assert keys=={key(st[i]) for g in menu for i in g['second']}
for s in names+list(more)+['aq']:
    if s=='aq':tb=aq(external,tc)[0];f=adv/'positions/frozen/aq.json'
    else:tb=load_src(s,external);f=adv/'calibration/frozen'/(s+'.json')
    record('S17/S18/S23 '+s,rows_from_indices(f,[r[0] for r in tb],'idx'))
expected=js(gen/'bio/overlap.json')
legacy=workspace.copy()
assert len(legacy)==expected['legacy_keys']==13601
allbio=[];s28=set()
for s,(name,h) in DB.items():
    use(runs/'bio'/name,h)
    rows=rowset(s,runs/'bio')
    strings=[row.get('mol',row.get('Drug',row.get('X'))) for row in rows]
    allbio.append((s,strings))
    for mode in ['scaffold','formula']:
        tag=s+'_'+mode
        f=gen/'bio/frozen'/(tag+'.json')
        c=record('S28 '+tag,rows_from_indices(f,strings,'idx'))
        assert len(legacy & c)==expected['legacy_match'][tag]
        assert c=={k for family in roster(rows,mode)[2] for k,i in family}
        s28.update(c)
assert len(s28)==expected['either_unique']==1274
for s,strings in allbio:record('Full S28 source '+s,strings)
# Use full inventories here including compounds not selected into the historical panels.
for s in ['davis','kiba']:
    f=s+'/ligands_can.txt'
    record('Full DeepDTA '+s,js(use(runs/'general/data'/f,js(gen/'panel/inputs.json')[f])).values())
p=use(runs/'general/kin2','48ead22a1f860cd0d5096fa87d5acd329f722fe8d65e693bb0be682a333e2a2c')
wb=openpyxl.load_workbook(io.BytesIO(p.read_bytes()),read_only=True,data_only=True)
seq=wb.worksheets[0].values;next(seq)
sm=[r[3] for r in seq if r[3]];wb.close()
assert len(sm)==645
record('Full PKIS2',sm)
p=use(tc/'database.txt',js(b/'results/value/freesolv/audit.json')['sha256'])
record('Full FreeSolv',(r.split(';')[1].strip() for r in p.read_text().splitlines() if r and not r.startswith('#')))
pampa=record('CycPeptMPDB PAMPA',readcol(use(b/'data/processed/pampa.csv'),'smiles'))
f=use(b/'results/pairs/edits.csv')
record('Edit edges, both ends',readcol(f,'parent_smiles')+readcol(f,'variant_smiles'))
for name,rel,col in [
  ('Rzepiela','cache/jm1c02090_si_001.csv','SMILES'),('Golosov','cache/jm0c01505_si_002.csv','SMILES String'),
  ('Ly','data/raw/ly2024_smiles.csv','SMILES'),('NPMMP','cache/b60/PAMPA.csv','SMILES'),
  ('SWE','cache/swePAMPA.csv','SMILES')]:
    p=use(b/rel)
    record(name,readcol(p,col))
    if name in {'NPMMP','SWE'}:record(name+' standardized',readcol(p,'Standardise_SMILES'))
p=use(b/'data/raw/litefold_pampa.jsonl')
record('LiteFold PAMPA',(json.loads(s)['row']['SMILES'] for s in p.read_text().splitlines()))
record('Thorpe provisional keys',thorpe()[0].values())
record('S22 test products',(r for g in js(use(adv/'peptide/lock.json'))['groups'] for r in g['smiles']))
data=encode(workspace)
assert len(data.splitlines())==len(workspace)
(out/'old.txt').write_bytes(data)
save(out/'audit.json',dict(rdkit=rdkit.__version__,unique=len(workspace),old_sha256=digest(data),
                           sources=sources,coverage=summary,legacy=len(legacy),bio_tests=len(s28)))
print('OK',len(workspace),digest(data))
