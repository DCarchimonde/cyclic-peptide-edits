"""Freeze alternate assay candidate sets with no outcome values. 
Use PYTHONPATH pointing to the B_PAMPA/scripts directory. 
"""
import sys, csv, argparse, hashlib, json, io
from pathlib import Path
from collections import defaultdict,Counter
from functools import lru_cache
from urllib.request import urlopen
from rdkit import Chem,rdBase
from pair_chemistry import canonical, identity, write_csv,EDIT
from public_source_recheck import structures,FILES
from orthogonal_screen import PINS,NPM_URL

# Ovadia Fig 2, top-left D-Ala, then clockwise as established from Fig. 1.
# Only the drawings enter this transcription. No data from Fig. 3 enter it.
POSITIONS="""1 1 2 2 3 3 4 4 5 5 6 6 7 12 8 13 9 14 10 15 11 16 12 23 13 24 14 25 15 26 16 34 17 35 18 36 19 45 20 46 21 56 22 123 23 124 24 125 25 126 26 134 27 136 28 145 29 146 31 234 32 235 33 236 34 245 37 345 38 346 41 1234 42 1235 43 1236 44 1245 45 1246 46 1256 47 1345 48 1346 49 1456 51 2346 52 2456 53 3456 54 2356 55 1356 56 23456 57 13456 58 12456 59 12356 60 12345""".split()
CODES=dict(zip(POSITIONS[::2],POSITIONS[1::2]))
assert len(CODES)==len(set(CODES.values()))==54
BASE='pep_CycPeptMPDB_Peptide_All.csv'
EXTRA={'old_Others.csv':(NPM_URL+'Others.csv','832fced904bb47eacf60c8ee3afafff76aba6adf5cde78541467c43ee7292cf8')}
SUPPLEMENTS={
  'jm5c01836_si_002.csv':('IsomericSmiles','MDCK'),
  'jm4c01956_si_003.csv':('SMILES','MDCK'),
  'jm2c00877_si_002.csv':('SMILES','Caco2'),
  'jm0c02036_si_001.csv':('SMILES','Caco2'),
  'jm5c02791_si_002.csv':('SMILE','Papp'),
}
EXTRA['jm0c02036_si_001.csv']=('https://ndownloader.figshare.com/files/26997312','9c3386ed855ce65deaee778bfa3a01018440f662377e393881a258dfc1b51bf9')
EXTRA['jm2c00877_si_002.csv']=('https://ndownloader.figshare.com/files/37644987','144e3fcc42addc13db400d1e34ffdd45b2eec86a203ded3dca5e622a5887e4db')
EXTRA['jm4c01956_si_003.csv']=('https://ndownloader.figshare.com/files/50002066','0509750b1eda05e277aaf341f9619a17b6cedcc04ecdd29d1ac698808d543322')
EXTRA['jm5c01836_si_002.csv']=('https://ndownloader.figshare.com/files/60569373','e72073e9cdb75da260a0f4f567efb9f4c9c4c0621d844c9a16a56c2a217efd5e')
EXTRA['jm5c02791_si_002.csv']=('https://ndownloader.figshare.com/files/61162001','21121e431c8f8b737acd51a411fa615d934b07a34f5eb2161c915d7f0ff1e986')
def gen_ovadia(sites):
    # Reconstruct exclusively the 54 published structures to test identity.
    sm=''.join(('N' if str(j) not in sites else 'N(C)')+('[C@H](C)C(=O)' if j==1 else '[C@@H](C)C(=O)') for j in range(1,7))
    sm=sm[0]+'1'+sm[1:-5]+'C1(=O)'
    m=Chem.MolFromSmiles(sm)
    if [code for _,code in Chem.FindMolChiralCenters(m)]!=['R','S','S','S','S','S']:raise ValueError(sm)
    return canonical(m)

@lru_cache(None)
def norm(s):
    m=Chem.MolFromSmiles(s)
    if not m:return ''
    for a in m.GetAtoms():a.SetAtomMapNum(0)
    return canonical(m)

def flatkey(g):
    if not g:return ''
    m=Chem.RWMol(Chem.MolFromSmiles(g))
    for i in sorted({row[3] for row in m.GetSubstructMatches(EDIT)},reverse=True):m.RemoveAtom(i)
    Chem.SanitizeMol(m)
    return identity(Chem.MolToSmiles(m,isomericSmiles=False),'flat')

def run(args):
    inputs={}; groups=defaultdict(lambda:defaultdict(set)); source_rows=Counter()
    def read(n):
        url,pin={**PINS,**FILES,**EXTRA}[n]
        paths=[d/n for d in args.inputs]
        raw=next((p.read_bytes() for p in paths if p.is_file()),None)
        if raw is None and args.download:
            with urlopen(url,timeout=180) as r:raw=r.read(90000000)
        if raw is None:raise FileNotFoundError(n)
        if hashlib.sha256(raw).hexdigest()!=pin:raise ValueError('Hash differs '+n)
        inputs[n]=dict(url=url,sha256=pin)
        for row in csv.DictReader(io.StringIO(raw.decode('utf-8-sig'),newline='')):
            yield row
    def add(key,s,code):
        source_rows[key[0]]+=1
        g=norm(s)
        if g and not structures(g)[0]:groups[key][g].add(code)
    known=set();dev=set()
    for r in read(BASE):
        if r['PAMPA'].strip():
            f=flatkey(norm(r['SMILES']))
            if f: known.add(f)
            if r['Source'] in ['2020_Townsend','2021_Kelly']:dev.add(f)
        for field in ['Caco2','MDCK','RRCK']:
            if r[field].strip():add((BASE,field,r['Source'],field),r['SMILES'],r['ID'])
    for n in ['swe.csv','npmmp.csv']:
        for r in read(n):
            f=flatkey(norm(r['SMILES']))
            if f:known.add(f)
    for n in ['caco_2.csv','mdck.csv','rrck.csv','old_Others.csv']:
        for r in read(n):
            if 'papp' not in r['Endpoint'].lower() and 'pabb' not in r['Endpoint'].lower():continue
            add((n,r['Assay'],r['Source'],'|'.join(r[k] for k in ('Citation','Endpoint','Standardized_Endpoint','Unit'))),r['SMILES'],r['ID'])
    for n,(field,assay) in SUPPLEMENTS.items():
        for j,r in enumerate(read(n),2):
            add((n,assay,'10.1021/acs.jmedchem.'+n.split('_')[0][2:],'whole file structural upper bound'),r[field],str(j))
    for i,sites in CODES.items():add(('Ovadia_Fig2','Caco2','10.1021/mp1003306','structural only'),gen_ovadia(sites),i)
    rows=[];ova=[];reason=Counter()
    for (archive,assay,src,section),graphs in sorted(groups.items()):
        options=defaultdict(dict)
        for g in graphs:
            for p,n in structures(g)[1]:options[p][g]=n
        for p,gs in sorted(options.items()):
            if len(set(gs.values()))<2:continue
            flat=flatkey(p)
            if src=='10.1021/mp1003306':link='Kessler (Marelli), Chatterjee (Ghosh)'
            elif src=='2015_Hewitt':link='Lokey, Pye (Townsend and Kelly)'
            elif src in {'2015_Bockus_2','2015_Marelli','2015_Wang','2018_Ramalho','2020_Le Roux','2024_Ly','2021_Kelly','10.1021/acs.jmedchem.0c00013'}:link='existing source, see author_clusters.tsv'
            else:link='unresolved'
            reason[link]+=1
            variants=sorted(gs,key=lambda g:gs[g])
            rec=dict(archive=archive,assay=assay,source=src,section=section,parent_id=identity(p),backbone=identity(structures(p)[2],'bb'),flat=flat,flat_pampa=int(flat in known),flat_dev=int(flat in dev),author_link=link,parent_observed=int(p in graphs),parent_record=','.join(sorted(graphs.get(p,[]))),n_options=len(gs),variant_records='|'.join(','.join(sorted(graphs[g])) for g in variants),parent_n_idx='|'.join(str(gs[g]) for g in variants),variant_ids='|'.join(identity(g) for g in variants))
            rows.append(rec)
            if archive=='Ovadia_Fig2':
                for g in variants:
                    code,=graphs[g]
                    ova.append(dict(parent_id=identity(p),parent_record=rec['parent_record'],option_record=code,sites_in_Fig2=CODES[code],parent_n_idx=gs[g],variant_id=identity(g),parent_smiles=p,variant_smiles=g))
    q={r['backbone'] for r in rows if r['archive']=='Ovadia_Fig2'}
    m={r['backbone'] for r in rows if r['source']=='2015_Marelli'}
    if len(q)!=1 or not q.issubset(m):raise RuntimeError("Expected exact stripped overlap with Marelli")
    if len(ova)!=154 or len(set(r['option_record'] for r in ova))!=54:raise RuntimeError("Check source graph transfer")
    args.out.mkdir(parents=True,exist_ok=True)
    write_csv(args.out/'candidate_inventory.csv',rows)
    write_csv(args.out/'ovadia_structure_queries.csv',ova)
    clear=[r for r in rows if not r['flat_pampa'] and r['author_link']=='unresolved']
    write_csv(args.out/'needs_review.csv',clear,list(rows[0]))
    info=dict(rdkit=rdBase.rdkitVersion,input_pins=inputs,rows_per_archive=source_rows,panels_by_archive=Counter(r['archive'] for r in rows),links=reason,candidates_for_review=len(clear),ovadia_backbones=len(set(r['backbone'] for r in rows if r['archive']=='Ovadia_Fig2')),ovadia_overlapping_flat_pampa=sum(r['flat_pampa'] for r in rows if r['archive']=='Ovadia_Fig2'),ovadia_distinct_records=len(set(r['option_record'] for r in ova)),table_sha256={n:hashlib.sha256((args.out/n).read_bytes()).hexdigest() for n in ['candidate_inventory.csv','ovadia_structure_queries.csv','needs_review.csv']})
    (args.out/'freeze.json').write_text(json.dumps(info,indent=2)+'\n')
    print({k:v for k,v in info.items() if k not in ('input_pins','table_sha256')})
if __name__=='__main__':
    q=argparse.ArgumentParser(description=__doc__)
    q.add_argument('--inputs',type=Path,nargs='+',default=[Path('inputs')]);q.add_argument('--download',action='store_true');q.add_argument('--out',type=Path,default=Path('results'))
    run(q.parse_args())
