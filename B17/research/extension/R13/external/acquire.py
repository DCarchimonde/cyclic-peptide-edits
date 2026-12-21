"""Optional network check. Regenerate the pinned ChEMBL 37 subset in a NEW folder; never overwrite the archive."""
import argparse,csv,hashlib,json,time,urllib.request
from pathlib import Path

base=Path(__file__).resolve().parent
ebi='https://www.ebi.ac.uk/chembl/api/data/'
prefix='https://raw.githubusercontent.com/CDDLeiden/Capricho/0ec273e8d72d58ff343489331c4784b6c8696212/'
path='notebooks/permeability_ids/ChEMBL-all-caco2-a2b-assays.txt'
def request(url):
 for i in range(4):
  try:
   with urllib.request.urlopen(url,timeout=60) as r:return r.read()
  except Exception:
   if i==3: raise
   time.sleep(1+2*i)
def small_doc(d):
 records=[{k:e[k] for k in ('document_chembl_id','year','doi','doc_type','pubmed_id')} for e in d['documents']]
 return (json.dumps(dict(documents=records),indent=2)+'\n').encode()
def main():
 ap=argparse.ArgumentParser(description=__doc__)
 ap.add_argument('destination',type=Path,help='New folder for the downloaded data. Must not exist.')
 target=ap.parse_args().destination
 if target.exists():raise FileExistsError(target)
 raw=request(prefix+path)
 assert hashlib.sha256(raw).hexdigest()=='89e0f9315b645a99c6b5c78af72749104d9625eceb8775dd5391fbc75cc56207'
 ids=raw.decode().split()
 assert len(ids)==len(set(ids))==92
 status=request(ebi+'status.json')
 if json.loads(status)['chembl_db_version']!='ChEMBL_37':raise RuntimeError('ChEMBL release changed. Use the archived subset in snap/.')
 target.mkdir(parents=True)
 (target/Path(path).name).write_bytes(raw)
 snap=target/'snap';snap.mkdir()
 (snap/'status.json').write_bytes(status)
 for j in range(0,len(ids),10):
  url=ebi+'activity.json?assay_chembl_id__in='+','.join(ids[j:j+10])+'&limit=1000&offset=0'
  data=request(url);x=json.loads(data)
  assert len(x['activities'])==x['page_meta']['total_count']
  (snap/(str(j)+'_0.json')).write_bytes(data)
 with (base/'candidate_roster.csv').open(encoding='utf-8',newline='') as f:candidates=list(csv.DictReader(f))
 for entity in ('assay','document'):
  labels=sorted(set(x[entity] for x in candidates));assert len(labels)==40
  for i in (0,20):
   url=ebi+entity+'.json?'+entity+'_chembl_id__in='+','.join(labels[i:i+20])+'&limit=1000'
   data=request(url);d=json.loads(data)
   assert len(d[entity+'s'])==20
   (snap/(entity+str(i)+'.json')).write_bytes(data if entity=='assay' else small_doc(d))
 def index(folder,tag,key,files):
  return {q[key]:q for f in folder.glob(files) for q in json.loads(f.read_bytes())[tag]}
 for tag,key,files in [('activities','activity_id','*_*.json'),('assays','assay_chembl_id','assay*.json'),('documents','document_chembl_id','document*.json')]:
  if index(snap,tag,key,files)!=index(base/'snap',tag,key,files):
   raise ValueError('Mismatch in '+tag+'. Keep the frozen archive for exact reproduction.')
 print('All activity and assay records and selected document fields reproduced.')
if __name__=='__main__':main()
