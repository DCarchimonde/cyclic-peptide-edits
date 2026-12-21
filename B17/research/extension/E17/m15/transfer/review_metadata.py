"""Post-lock metadata check. Never alter the original roster."""
import csv,json
from pathlib import Path
P=Path(__file__).resolve().parent
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
a=read(P/'final_roster.csv')
m={i['assay']:i for i in read(P/'metadata.csv')}
assert all((m[i['assay']]['organism'],m[i['assay']]['cell'],m[i['assay']]['format'])==('Homo sapiens','Caco-2','BAO_0000219') for i in a)
for token,ids in [('basolateral to apical',{'26'}),('intrinsic',{'75','76'})]:
 assert {i['group'] for i in a if token in m[i['assay']]['description'].lower()}==ids
retained=[i for i in a if i['group'] not in ('26','75','76')]
assert [len(retained),len(set(i['group'] for i in retained)),len(set(i['document'] for i in retained))]==[473,118,106]
assert all(i['activity_comment'] is None and not i['activity_properties'] for i in json.loads((P/'outcomes.json').read_bytes())['activities'] if i['assay_chembl_id']=='CHEMBL3404760')
assert len({m[i['assay']]['doi'].lower() for i in a})==108
old={i['doi'].lower() for i in read(P.parents[2]/'R13/external/document_check.csv')}
assert not old&{m[i['assay']]['doi'].lower() for i in a}
print('PASS strict manual metadata screen. Remove IDs 26, 75, 76 and replan with 236 reads.')
