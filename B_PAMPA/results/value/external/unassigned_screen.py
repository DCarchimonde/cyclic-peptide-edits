"""A stereochemistry-relaxed, outcomes-excluded structural lead search. 
Run python unassigned_screen.py /path/to/inputs. The three CSV/JSONL sources and their pinned retrieval addresses are in scripts/public_source_recheck.py. 
This is a candidate search only, not a reclassification of peptide evidence.
"""
import csv,json,sys,hashlib
from pathlib import Path
from collections import defaultdict,Counter
from rdkit import Chem,rdBase
from functools import lru_cache
pat=Chem.MolFromSmarts("[C;X3](=[O])-[N;H0;X3;+0](-[CH3;D1;!R])-[C;X4]-[C;X3](=[O])")
@lru_cache(None)
def process(s):
    m=Chem.MolFromSmiles(s)
    if not m or not any(len(r)>=9 for r in m.GetRingInfo().AtomRings()): return None
    if len(Chem.GetMolFrags(m))>1:
        ms=[x for x in Chem.GetMolFrags(m,asMols=True) if any(len(r)>=9 for r in x.GetRingInfo().AtomRings())]
        if len(ms)!=1:return None
        m=ms[0]
    missing=any(x.specified==Chem.StereoSpecified.Unspecified for x in Chem.FindPotentialStereo(m))
    Chem.RemoveStereochemistry(m)
    achiral=Chem.MolToSmiles(m)
    parents=set()
    for _,_,_,j,_,_,_ in m.GetSubstructMatches(pat):
        r=Chem.RWMol(m)
        r.RemoveAtom(j);Chem.SanitizeMol(r)
        parents.add(Chem.MolToSmiles(r))
    return achiral,parents,missing
def read(file):
    if file.suffix=='.jsonl':
        for line in file.open():
            row=json.loads(line)['row']
            yield (row['Source'],row['SMILES'])
    else:
        for row in csv.DictReader(file.open(encoding='utf-8-sig')):
            yield (row['Citation']+' '+row['Source'],row['SMILES'])
def audit(path):
    groups=defaultdict(lambda:defaultdict(set))
    missing=defaultdict(set)
    seen=defaultdict(set)
    for source,s in read(path):
        q=process(s)
        if q:
            g,parents,err=q
            if err: missing[source].add(g)
            seen[source].add(g)
            for p in parents:groups[source][p].add(g)
    for source in sorted(groups):
        q={p:v for p,v in groups[source].items() if len(v)>1}
        if not q: continue
        yield [path.name,source,len(seen[source]),len(q),sum(p in seen[source] for p in q),sum(bool((set([p])|v) & missing[source]) for p,v in q.items())]
if __name__=='__main__':
    root=Path(sys.argv[1])
    with open('connectivity_candidates.tsv','w') as f:
        writer=csv.writer(f,delimiter='\t')
        writer.writerow(['archive','source','macrocyclic_connectivities','candidate_parents','candidate_parents_observed','candidate_parents_touching_unassigned_centres'])
        for name in ['swe.csv','npmmp.csv','litefold.jsonl']:
            path=root/name
            print(rdBase.rdkitVersion,path.name,hashlib.sha256(path.read_bytes()).hexdigest(),flush=True)
            writer.writerows(audit(path));f.flush()
