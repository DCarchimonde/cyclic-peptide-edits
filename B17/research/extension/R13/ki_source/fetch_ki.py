"""Download 23 MoleculeACE Ki snapshots by checked Git object ID, without inspecting responses.
Usage: python -B fetch_ki.py (writes a sibling ki/ directory and ki_manifest.tsv).
Source attribution and licence in README_ki.md. Python standard library only."""
import csv, hashlib, urllib.request, pathlib, time, json, re, io, concurrent.futures
root=pathlib.Path(__file__).resolve().parent
out=root/'ki'
out.mkdir(exist_ok=True)
repo='molML/MoleculeACE'
pin='7e6de0bd2968c56589c580f2a397f01c531ede26'
directory='MoleculeACE/Data/benchmark_data/'
treefile=root/'ki_tree.json'
def fetch(url):
 with urllib.request.urlopen(url,timeout=40) as f:return f.read()
def gitsha(b):return hashlib.sha1(b'blob '+str(len(b)).encode('ascii')+b'\0'+b).hexdigest()
def grab(obj):
 path=pathlib.Path(obj['path'])
 name=path.name
 assert re.fullmatch('CHEMBL[0-9]+_Ki[.]csv',name) and path.parent.as_posix()+'/'==directory
 file=out/name
 for turn in range(4):
  try:
   if file.exists() and gitsha(file.read_bytes())==obj['sha']:raw=file.read_bytes()
   elif (root/name).exists() and gitsha((root/name).read_bytes())==obj['sha']:raw=(root/name).read_bytes()
   else:
    url='https://raw.githubusercontent.com/'+repo+'/'+(pin if turn in (0,2) else 'main')+'/'+obj['path']
    raw=fetch(url)
   assert len(raw)==obj['size'] and gitsha(raw)==obj['sha']
   rows=csv.reader(io.StringIO(raw.decode('utf-8-sig')))
   h=next(rows)
   assert 'smiles' in h and 'y [pEC50/pKi]' in h
   n=sum(1 for _ in rows)
   file.write_bytes(raw)
   print('OK',name,n,flush=True)
   return dict(file=name,rows=n,bytes=len(raw),git_blob_sha1=obj['sha'],sha256=hashlib.sha256(raw).hexdigest(),url='https://raw.githubusercontent.com/'+repo+'/'+pin+'/'+obj['path'])
  except Exception as e:print('retry',name,str(e),flush=True);time.sleep(1+turn)
 raise RuntimeError(name)
if __name__=='__main__':
 if not treefile.exists():
  for name in [pin,'main']:
   try:
    d=json.loads(fetch('https://api.github.com/repos/'+repo+'/git/trees/'+name+'?recursive=1'))
    assert d['sha']==pin and not d['truncated']
    kl=[{k:obj[k] for k in ('path','sha','size')} for obj in d['tree'] if re.fullmatch(directory+r'CHEMBL[0-9]+_Ki[.]csv',obj['path'])]
    assert len(kl)==23
    treefile.write_text(json.dumps(dict(commit=pin,entries=kl),indent=2)+'\n')
    break
   except Exception as e:print('tree retry',str(e))
 tree=json.loads(treefile.read_text())
 assert tree['commit']==pin and len(tree['entries'])==23
 with concurrent.futures.ThreadPoolExecutor(8) as ex:
  rows=sorted(list(ex.map(grab,tree['entries'])),key=lambda x:x['file'])
 assert len({r['file'] for r in rows})==23
 with (root/'ki_manifest.tsv').open('w',encoding='utf8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
  w.writeheader();w.writerows(rows)
 (root/'ki_SHA256SUMS.txt').write_text(''.join(r['sha256']+'  ki/'+r['file']+'\n' for r in rows))
 print('all git blob and length checks passed',len(rows),sum(r['rows'] for r in rows))
