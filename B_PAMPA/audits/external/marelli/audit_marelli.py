"""Check four published PAMPA entries against B125. No fitting or relabeling.

Run from B_PAMPA with scripts on PYTHONPATH. The optional AIO-Perm zip
provides a second view for cross-assay duplicate checks.
"""
from argparse import ArgumentParser
from collections import defaultdict
from decimal import Decimal
from hashlib import sha256
import io
import json
import csv
from pathlib import Path
import zipfile
from rdkit import Chem, rdBase
from external_files import _keys, MIRROR
from pair_chemistry import ROOT, canonical, edits_for, read_csv

# Visual transcription of Marelli et al., Chemistry 2015, 21, 8025.
# Table 1, log Pe at pH 7.4. Document number, second position, mean, SD.
TABLE = {
    '1019': ('1',  6, '-8.3', '0.1'),
    '1020': ('1*', 6, '-8.2', '0.0'),
    '1021': ('2',  5, '-8.2', '0.2'),
    '1022': ('2*', 5, '-8.3', '0.1'),
}
ZIP_MEMBER = 'data/permeability_data/dataset/CycPeptMPDB_Peptide_All.csv'
ZIP_MEMBER_SHA = '54e2be28199c0c3a8d6d0923192161d418eca8efd5c9b804e9bceae2faa52e51'
MAR = '2015_Marelli'


def check(flag, why):
    if not flag:
        raise ValueError(why)


def read_rows(path):
    raw = path.read_bytes()
    check(sha256(raw).hexdigest()==MIRROR, 'PAMPA mirror changed')
    return [json.loads(x)['row'] for x in raw.splitlines() if x]


def graph_check(s, starred, expected):
    """Map the published positions by following backbone carbonyl-to-N bonds."""
    m = Chem.MolFromSmiles(s)
    cips = dict(Chem.FindMolChiralCenters(m,includeUnassigned=True))
    unique = 'S' if starred else 'R'
    opposite = 'R' if starred else 'S'
    check(sorted(cips.values())==sorted([unique]+5*[opposite]),'CIP sequence')
    origin, = [k for k,c in cips.items() if c==unique]
    current = origin
    seen = set()
    methyl = []
    for site in range(1,7):
        seen.add(current)
        ns = m.GetAtomWithIdx(current).GetNeighbors()
        n, = [a for a in ns if a.GetAtomicNum()==7]
        if n.GetDegree()==3:
            methyl.append(site)
        co, = [a for a in ns if a.GetAtomicNum()==6 and a.GetDegree()==3]
        nxt, = [a for a in co.GetNeighbors() if a.GetAtomicNum()==7]
        current, = [a.GetIdx() for a in nxt.GetNeighbors() if a.GetIdx() in cips]
    check(current==origin and seen==set(cips) and methyl==[1,expected], 'Position mismatch')
    # Compare after inversion, without pooling the two stereospecific rows.
    for idx in cips:
        m.GetAtomWithIdx(idx).InvertChirality()
    return canonical(m)


def duplicate_check(rows,targets):
    hits = defaultdict(list)
    for r in rows:
        g = r['SMILES']
        if not g:
            continue
        key = _keys(g)
        if not key:
            continue
        for j in range(4):
            if key[j] in targets[j]:
                hits[str(j)].append(str(r['ID']))
    return {k:sorted(v,key=int) for k,v in hits.items()}


def main(aio):
    mirror = read_rows(ROOT/'data/raw/litefold_pampa.jsonl')
    source = {str(r['ID']):r for r in mirror if str(r['ID']) in TABLE}
    snapshot = {r['record_id'].split(':')[-1]:r for r in read_csv(ROOT/'data/processed/pampa.csv')
                if r['source']==MAR}
    path = ROOT/'results/multicentre/lock/inventory.csv'
    lock = {r['variant']:r for r in read_csv(path) if r['source']==MAR}
    check(set(lock)==set(TABLE)==set(source),'ID set')
    records = []
    keys = {}
    for i,(compound,pos,mean,sd) in TABLE.items():
        r, x, z = source[i], snapshot[i],lock[i]
        star = compound.endswith('*')
        label = 'NMe(1,'+str(pos)+')CHA'+('*' if star else '')+' ('+compound+')'
        check(r['Source']==MAR and label==r['Original_Name_in_Source_Literature']==z['name'],'ID mapping')
        check(not r['Same_Peptides_ID'] and str(r['Structurally_Unique_ID'])==i,'Archive alias')
        check(Decimal(str(r['PAMPA']))==Decimal(mean)==Decimal(x['target']),'Mean mismatch')
        check(x['endpoint']=='PAMPA_log10_cm_per_s' and x['label_relation']=='eq','Endpoint')
        check(z['status']=='point' and z['role']=='eligible' and z['parent']=='','Panel status')
        keys[i] = _keys(r['SMILES'])
        check(keys[i]==_keys(x['smiles']),'Different graph across releases')
        inverted = graph_check(r['SMILES'],star,pos)
        other = str(int(i)+(-1 if star else 1))
        check(inverted==_keys(source[other]['SMILES'])[0],'Failed inversion')
        records.append(dict(id=i,compound=compound,mean=mean,sd=sd,second_position=pos))
    targets = list(map(set,zip(*keys.values())))
    check(list(map(len,targets))==[4,2,2,1],'Unexpected structure counts')
    delta = {}
    for i,j in [('1019','1021'),('1020','1022')]:
        check(lock[i]['group_id']==lock[j]['group_id'],'Panel assignment')
        e1,e2 = [edits_for(keys[k][0])[0] for k in (i,j)]
        parent, = set(e1)&set(e2)
        check(e1[parent][0]!=e2[parent][0],'Overlapping sites')
        delta[j+' minus '+i] = float(Decimal(TABLE[j][2])-Decimal(TABLE[i][2]))
    check(len({x['group_id'] for x in lock.values()})==2 and
          len({x['flat'] for x in lock.values()})==len({x['cluster'] for x in lock.values()})==1,
          'Cluster mismatch')
    wang, = [r for r in mirror if str(r['ID'])=='1094']
    bound, = [r for r in read_csv(ROOT/'configs/wang2015_pampa.csv')
              if r['record_id']=='CycPeptMPDB_record:1094']
    check(wang['Source']=='2015_Wang' and bound['source_compound']=='Compound.50'
          and bound['observation']=='upper_bound' and Decimal(bound['log10_upper_bound'])==-8,
          'Wang control status')
    matches = [k in family for k,family in zip(_keys(wang['SMILES']),targets)]
    check(matches==[False,True,True,True],'Wang overlap')
    check(not any(r['source']=='2015_Wang' and r['variant']=='1094' for r in read_csv(path)),
          'Wang 1094 unexpectedly present')
    flat = lock['1019']['flat']
    check({r['source'] for r in read_csv(path) if r['flat']==flat}=={MAR},
          'Shared flat backbone enters another locked study')
    report = dict(doi='10.1002/chem.201501270',page=8025,table=1,pH=7.4,
        endpoint='PAMPA log10 Pe in cm/s',n_reported_per_compound=4,
        wang_1094=dict(same_axis=matches,observation=bound['observation'],
                       log10_upper_bound=bound['log10_upper_bound'],in_lock=False),
        records=records,site5_minus_site6=delta,mean_of_contrasts=sum(delta.values())/2,
        axis_order=['graph','stripped','nonisomeric_graph','nonisomeric_stripped'],
        distinct_counts=list(map(len,targets)),mirror_entries=len(mirror),
        mirror_hits=duplicate_check(mirror,targets),mirror_sha256=MIRROR,
        inventory_sha256=sha256(path.read_bytes()).hexdigest(),rdkit=rdBase.rdkitVersion)
    if aio:
        with zipfile.ZipFile(aio) as z:
            buf=z.read(ZIP_MEMBER)
        check(sha256(buf).hexdigest()==ZIP_MEMBER_SHA,'Unexpected additional archive')
        rows=list(csv.DictReader(io.StringIO(buf.decode('utf-8-sig'))))
        report.update(cross_assay_hits=duplicate_check(rows,targets),
                      cross_assay_entries=len(rows),cross_assay_sha256=ZIP_MEMBER_SHA)
    return report


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--aio',type=Path)
    parser.add_argument('--out',type=Path,required=True)
    args = parser.parse_args()
    with rdBase.BlockLogs():
        report = main(args.aio)
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
