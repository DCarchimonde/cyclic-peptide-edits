"""Retrieve all seven current EC50 tables of the pinned MoleculeACE benchmark.
The included Git snapshot records all files directly in benchmark_data.
Only byte checksums, header names and row counts are inspected.
"""
import csv, hashlib, urllib.request, pathlib, time, json, re, io, concurrent.futures
root=pathlib.Path(__file__).resolve().parent
out=root/'raw'
pin='7e6de0bd2968c56589c580f2a397f01c531ede26'
directory='MoleculeACE/Data/benchmark_data/'
treefile=root/'benchmark_tree.json'
treehash='b614bd2619deb2b37bdbcc43128905bc3af45ac0d5173bf1fce59eb17cd06fa7'
def require(test,note):
 if not test:raise RuntimeError(note)
def sha(b):return hashlib.sha256(b).hexdigest()
def gitsha(b):return hashlib.sha1(b'blob '+str(len(b)).encode('ascii')+b'\0'+b).hexdigest()
def snapshot():
 b=treefile.read_bytes().replace(b'\r\n',b'\n')
 require(sha(b)==treehash,'Snapshot metadata digest mismatch')
 tree=json.loads(b);require(tree['commit']==pin,'Wrong revision')
 z=[obj for obj in tree['entries'] if obj['path'].endswith('.csv')]
 ec=[obj for obj in z if re.fullmatch(directory+'CHEMBL[0-9]+_EC50[.]csv',obj['path'])]
 ki=[obj for obj in z if re.fullmatch(directory+'CHEMBL[0-9]+_Ki[.]csv',obj['path'])]
 require(len(ec)==7 and len(ki)==23 and len(z)==30 and len(set(o['path'] for o in ec))==7,'Incomplete snapshot inventory')
 return ec
def grab(obj):
 name=pathlib.Path(obj['path']).name
 file=out/name
 url='https://raw.githubusercontent.com/molML/MoleculeACE/'+pin+'/'+obj['path']
 if not file.exists():
  for turn in range(3):
   try:
    with urllib.request.urlopen(url,timeout=60) as r:raw=r.read()
    break
   except OSError:
    if turn==2:raise
    time.sleep(2+turn)
 else:raw=file.read_bytes()
 require(len(raw)==obj['size'] and gitsha(raw)==obj['sha'],'Length or Git SHA-1 mismatch for '+name)
 rows=csv.reader(io.StringIO(raw.decode('utf-8-sig')))
 h=next(rows)
 require('smiles' in h and 'y [pEC50/pKi]' in h,'Unexpected header for '+name)
 n=sum(1 for _ in rows)
 if not file.exists():file.write_bytes(raw)
 print('OK',name,n,flush=True)
 return dict(file=name,rows=n,bytes=len(raw),git_blob_sha1=obj['sha'],sha256=sha(raw),url=url)
if __name__=='__main__':
 out.mkdir(exist_ok=True)
 with concurrent.futures.ThreadPoolExecutor(7) as ex:
  rows=sorted(list(ex.map(grab,snapshot())),key=lambda x:x['file'])
 m=io.StringIO()
 w=csv.DictWriter(m,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
 w.writeheader();w.writerows(rows)
 for name,s in [('ec50_manifest.tsv',m.getvalue()),('ec50_SHA256SUMS.txt',''.join(r['sha256']+'  raw/'+r['file']+'\n' for r in rows))]:
  file=root/name
  if file.exists():require(file.read_text(encoding='utf8')==s,name+' does not match')
  else:file.write_bytes(s.encode())
 print('All Git blob and length checks passed',len(rows),sum(r['rows'] for r in rows))
