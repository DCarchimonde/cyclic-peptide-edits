"""Pinned tables, identity-only splits and positional modification families."""
import os,sys,csv,json,gzip,zipfile,io,hashlib,urllib.request,subprocess,math
from pathlib import Path
from collections import defaultdict,Counter
BASE=Path(__file__).resolve().parent
SYN=BASE.parents[1]
sys.path.insert(0,str(SYN/'transfer'))
import plan as P
from rdkit import Chem
import openpyxl
from functools import lru_cache
import numpy as np
files={'Datasets.xlsx':'a5f998a690ff48d820afe11b23d2522e95ff11764f6d13c773749750f3ea8d42',
'chemicals-1.5.2-py3-none-any.whl':'f85ef7f36e77fee634686c26562929ee61026cd548d89cebd57b2251ca843d6e'}
names=['site','logp','tb','tm','ri','syr']
def check(cache):
    cache.mkdir(parents=True,exist_ok=True)
    for k,v in files.items():
        dest=cache/k
        if not dest.exists():
            if k.endswith('xlsx'):
                url='https://zenodo.org/api/records/19387552/files/Datasets.xlsx/content'
                dest.write_bytes(urllib.request.urlopen(url,timeout=180).read())
            else:
                subprocess.check_call([sys.executable,'-m','pip','download','--no-deps','--only-binary=:all:','chemicals==1.5.2','-d',str(cache)])
        assert P.checksum(dest)==v
@lru_cache(None)
def wheel(cache):
    return zipfile.ZipFile(cache/list(files)[1])
def raw(cache,key):
    x=wheel(cache).read('chemicals/'+key)
    if key.endswith('.gz'):x=gzip.decompress(x)
    return io.StringIO(x.decode('utf-8-sig'))
@lru_cache(None)
def lookup(cache):
    d=defaultdict(set)
    for name in ['small','large']:
        for r in csv.reader(raw(cache,'Identifiers/chemical identifiers pubchem '+name+'.tsv'),delimiter='\t',quoting=csv.QUOTE_NONE):
            if len(r)>4 and r[4]:d[r[1]].add(r[4])
    return {k:next(iter(v)) for k,v in d.items() if len(v)==1}
def valid(a):
    try:return math.isfinite(float(a))
    except (ValueError,TypeError):return False
@lru_cache(None)
def sang(cache):
    wb=openpyxl.load_workbook(cache/'Datasets.xlsx',read_only=True,data_only=True)
    t=wb.worksheets[0].values;header=next(t);assert header[1]=='SMILES' and header[8]=='logP'
    rows=[(r[1],-float(r[8]),None) for r in t if valid(r[8])];wb.close()
    return rows
def records(cache,src):
    if src in ('site','logp'):return sang(cache)
    paired=src in ('tb','tm')
    f={'ri':'Misc/CRC Handbook Organic RI.csv','syr':'Environment/Syrres logP data.csv.gz'}.get(src,'Misc/Physical Constants of Organic Compounds.csv')
    key={'ri':'RI','syr':'logP','tm':'Tm','tb':'Tb'}[src]
    other={}
    if paired:
        for a in csv.DictReader(raw(cache,'Misc/webbook_constants.tsv'),delimiter='\t'):
            if valid(a[key]):other[a['CAS'].replace('-','')]=float(a[key])
    joins=lookup(cache);ret=[]
    for a in csv.DictReader(raw(cache,f),delimiter='\t'):
        if src=='ri' and (not valid(a['RIT']) or abs(float(a['RIT'])-293.15)>1.e-6):continue
        cas=a['CAS']
        if cas not in joins or not valid(a[key]):continue
        ret.append((joins[cas],float(a[key])*(-1 if src=='syr' else 1),other.get(cas.replace('-',''))))
    return ret

def family(k):
    mol=Chem.MolFromSmiles(k)
    for atom in mol.GetAtoms():
        if atom.GetDegree()!=1 or atom.GetFormalCharge() or atom.GetIsotope() or atom.GetNumRadicalElectrons():continue
        atomtype=atom.GetSymbol()
        if atomtype not in {'C','N','O','F','Cl','Br'}:continue
        wanted={'C':3,'N':2,'O':1}.get(atomtype,0)
        if atom.GetTotalNumHs()!=wanted:continue
        nbr=atom.GetNeighbors()[0]
        if not nbr.GetIsAromatic() or nbr.GetAtomicNum()!=6 or nbr.GetFormalCharge():continue
        if mol.GetBondBetweenAtoms(atom.GetIdx(),nbr.GetIdx()).GetBondType()!=Chem.BondType.SINGLE:continue
        e=Chem.RWMol(mol)
        e.GetAtomWithIdx(nbr.GetIdx()).SetNoImplicit(False)
        e.RemoveAtom(atom.GetIdx())
        m=e.GetMol();Chem.SanitizeMol(m)
        yield Chem.MolToSmiles(m,False),atomtype

def positional(gs):
    f=defaultdict(dict)
    for g in gs:
        for row in g:
            for a in set(family(row[0])):f[a][row[0]]=row
    valid_groups=[(a,g) for a,g in f.items() if 3<=len(g)<=24]
    taken=set();groups=[];edits=[];parents=set()
    for (parent,edit),g in sorted(valid_groups,key=lambda z:(-len(z[1]),P.digest('|'.join(z[0])))):
        if taken.intersection(g):continue
        taken.update(g);groups.append(sorted(g.values(),key=lambda u:P.digest(u[0])))
        edits.append(edit);parents.add(parent)
    return groups,dict(eligible=len(valid_groups),unique_parents=len(parents),edits=dict(Counter(edits)))
def split(src,rows):
    training,gs,_=P.partition(src,[{'smiles':s} for s,_,_ in rows])
    meta={}
    if src=='site':gs,meta=positional(gs)
    if src in ('tb','tm'):gs=[[v for v in g if rows[v[1]][2] is not None] for g in gs]
    gs=[g for g in gs if 3<=len(g)<=24]
    tags={k for g in gs for k,_,_ in g}
    assert len(tags)==sum(map(len,gs)) and not tags.intersection(k for k,_ in training)
    return training,gs,dict(rows=len(rows),training=len(training),menus=len(gs),products=len(tags),**meta)
