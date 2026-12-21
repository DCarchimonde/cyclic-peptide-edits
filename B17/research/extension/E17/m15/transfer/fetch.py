"""Acquire the ChEMBL 37 Caco2 cell target Papp subset; archive responses locally."""
from concurrent.futures import ThreadPoolExecutor
import urllib.request,json,time,hashlib
from pathlib import Path
root=Path(__file__).resolve().parent
snap=root/'capture'
snap.mkdir(exist_ok=True)
b='https://www.ebi.ac.uk/chembl/api/data/'
def get(frag,stem):
 p=snap/(stem+'.json')
 if p.exists():return json.loads(p.read_bytes())
 for i in range(4):
  try:
   data=urllib.request.urlopen(b+frag,timeout=80).read()
   obj=json.loads(data)
   p.write_bytes(data);return obj
  except Exception as e:
   print(i,stem,str(e),flush=True)
   if i==3:raise
   time.sleep(i+1)
def page(offset):
 obj=get('activity.json?target_chembl_id=CHEMBL614058&standard_type=Papp&limit=1000&offset='+str(offset),'set'+str(offset))
 print(obj['page_meta'],flush=True)
 assert obj['page_meta']['total_count']==3878
 return obj['activities']
if __name__=='__main__':
 assert get('status.json','status')['chembl_db_version']=='ChEMBL_37'
 with ThreadPoolExecutor(max_workers=4) as p:
  rows=sum(p.map(page,range(0,3878,1000)),[])
 assert len(rows)==len(set(i['activity_id'] for i in rows))==3878
