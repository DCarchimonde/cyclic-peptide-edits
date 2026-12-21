"""Check all 40 candidate Caco-2 assays against separate ChEMBL assay and document metadata.
No score is read as a quantity. The final inclusion mask is enforced separately by roster.py.
"""
from pathlib import Path
import csv,re,hashlib,collections,json,io
root=Path(__file__).resolve().parent
def listing(name):
 with (root/name).open(encoding='utf-8',newline='') as f:return list(csv.DictReader(f))
def idx(mask,tag,key):
 return {e[key]:e for f in sorted((root/'snap').glob(mask)) for e in json.loads(f.read_bytes())[tag]}
def h(n):return hashlib.sha256((root/n).read_bytes()).hexdigest()
assert h('final_roster.csv')=='6d17ab11cd45f5e44a5730fa84fb640904033596375020e9458e4a2e771c84b2'
assert h('ChEMBL-all-caco2-a2b-assays.txt')=='89e0f9315b645a99c6b5c78af72749104d9625eceb8775dd5391fbc75cc56207'
assert json.loads((root/'snap/status.json').read_bytes())['chembl_db_version']=='ChEMBL_37'
activ=idx('*_*.json','activities','activity_id')
meta=idx('assay*.json','assays','assay_chembl_id')
docs=idx('document*.json','documents','document_chembl_id')
assert len(activ)==2541 and len(meta)==len(docs)==40
assert {a['assay_chembl_id'] for a in activ.values()}==set((root/'ChEMBL-all-caco2-a2b-assays.txt').read_text().split())
units={"10'-6 cm/s":1.,"10^-6 cm/s":1.,'ucm/s':1.,'nm/s':.1}
pre=listing('candidate_roster.csv');fin=listing('final_roster.csv')
assert len({x['key'] for x in pre})==len(pre)==312
assert len({x['key'] for x in fin})==len(fin)==309
assert len({x['core'] for x in fin})==len({x['group'] for x in fin})==68
assert len({x['document'] for x in fin})==len({x['assay'] for x in fin})==39
assert {x['key'] for x in pre if x['assay']!='CHEMBL930649'}=={x['key'] for x in fin}
for g in {x['group'] for x in fin}:
 selected=[x for x in fin if x['group']==g]
 assert len({(x['assay'],x['core']) for x in selected})==1
 assert 3<=len(selected)<=8
 assert len({x['unit'] for x in selected})==1
rows=[]
for key,assay in sorted(meta.items()):
 candidates=[r for r in pre if r['assay']==key]
 selected=[r for r in fin if r['assay']==key]
 assert candidates
 desc=assay['description']
 assert re.search('apical (?:side )?to bas(?:olateral|al)',desc.lower())
 assert not re.search('inhibitor|treated|passive|in presence|overexpress|knockout|basolateral (?:side )?to apical',desc.lower())
 assert assay['assay_organism']=='Homo sapiens' and assay['assay_cell_type']=='Caco-2'
 assert assay['bao_label']=='cell-based format' and assay['assay_type']=='A'
 doc=docs[assay['document_chembl_id']]
 assert doc['doc_type']=='PUBLICATION' and doc['doi']
 for r in candidates:
  a=activ[int(r['activity_id'])]
  assert a['assay_chembl_id']==key and a['assay_description']==desc
  assert a['document_chembl_id']==r['document']==doc['document_chembl_id']
  assert a['relation']==a['standard_relation']=='=' and a['type']==a['standard_type']=='Papp'
  assert a['units']==a['standard_units']==r['unit']
  assert float(r['multiplier'])==units[r['unit']]
  assert a['molecule_chembl_id']==r['molecule']
  assert not a['activity_comment'] and not a['data_validity_comment'] and not a['potential_duplicate']
 rows.append(dict(assay=key,document=assay['document_chembl_id'],year=doc['year'],doi_from_chembl=doc['doi'],description=desc,organism=assay['assay_organism'],cell=assay['assay_cell_type'],units=' | '.join(sorted({r['unit'] for r in candidates})),multiplier_to_micro_cm_s=' | '.join(sorted({r['multiplier'] for r in candidates})),initial_n=len(candidates),final_n=len(selected),final_groups=len({r['group'] for r in selected})))
with io.StringIO(newline='') as f:
 w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
 body=f.getvalue().encode('utf-8')
out=root/'assay_review.csv'
if out.exists():assert out.read_bytes()==body
else:out.write_bytes(body)
print('PASS. 40 candidate assays, 312 activity-to-metadata matches. 39 assays, 68 groups, 309 keys in the final roster.')
import unicodedata
def title_key(k):
 k=unicodedata.normalize('NFKD',re.sub(r'<[^>]+>','',k.lower()))
 return ''.join(x for x in k if x.isalnum()).replace('α','alpha').replace('β','beta').replace('λ','lambda')
checks=listing('document_check.csv')
assert len(checks)==40 and set(docs)=={r['document'] for r in checks}
for row in checks:
 assert docs[row['document']]['doi'].lower()==row['doi'].lower()
 assert title_key(row['title_chembl'])==title_key(row['title_crossref'])
print('PASS. 40 DOI identifiers and normalized publication titles matched archived Crossref responses.')
