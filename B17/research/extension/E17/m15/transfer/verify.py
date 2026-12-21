"""Offline check for the PappExtra panel and optional raw snapshot."""
from pathlib import Path
import csv,json,hashlib,re
from collections import Counter
P=Path(__file__).resolve().parent
R=P.parents[2]/'R13'
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def load(p):return json.loads(p.read_bytes())
def verify(p):
 for line in p.read_text().splitlines():
  k,f=line.split('  ',1)
  assert hashlib.sha256((P/f).read_bytes()).hexdigest()==k,f
verify(P/'SCREEN.sha256')
# Distribution copy has minimal document metadata (see REDISTRIBUTION.md).
if (P/'capture').is_dir():
 first = (P/'capture/document0.json')
 sample = load(first)['documents'][0]
 verify(P/('raw.sha256' if 'abstract' in sample else 'capture_public.sha256'))
a=read(P/'final_roster.csv');b={i['activity_id']:i for i in load(P/'outcomes.json')['activities']}
prior={v['document_chembl_id'] for f in (R/'external/snap').glob('*_*.json') for v in load(f)['activities']}
old=read(R/'external/final_roster.csv')
assert len(prior)==89 and not {i['document'] for i in a}&prior
for key in ['key','core','assay','document']:
 assert not {i[key] for i in old}&{i[key] for i in a}
p=load(R/'model/Papp.json')
assert not set(p['fitted_keys'])&{i['key'] for i in a}
assert not set(p['fitted_cores'])&{hashlib.sha256(i['core'].encode()).hexdigest() for i in a}
m={v['assay']:v for v in read(P/'metadata.csv')}
assert len(a)==len(b)==len(set(i['key'] for i in a))
for i in a:
 e=b[int(i['activity_id'])]
 t=m[i['assay']]
 assert t['meta_eligible']=='1' and t['doi'] and t['document']==i['document']
 assert e['assay_chembl_id']==i['assay'] and e['document_chembl_id']==i['document']
 assert e['standard_type']==e['type']=='Papp' and e['standard_relation']==e['relation']=='='
 assert e['standard_units']==i['unit']==e['units'] and float(e['standard_value'])>0
 assert float(i['multiplier'])==(.1 if i['unit']=='nm/s' else 1)
 assert e['assay_description']==t['description'] and re.search('apical (?:side )?to bas(?:olateral|al)',t['description'].lower())
assert all(3<=n<=8 for n in Counter(i['group'] for i in a).values())
assert len(set(i['group'] for i in a))==len(set(i['core'] for i in a))
print('PASS PappExtra eligibility hashes, disjoint documents, assay matching, excluded R13 test and fitted keys/scaffolds. Candidates, groups, documents:',len(a),len(set(i['group'] for i in a)),len(set(i['document'] for i in a)))
