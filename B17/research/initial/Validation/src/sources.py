"""Pinned measurement tables. Downloads are opt-in. No credentials required."""
from pathlib import Path
from hashlib import sha256
import urllib.request, time
R=Path(__file__).resolve().parents[1]
raw=R/'raw'
base='https://huggingface.co/datasets/openadmet/openadmet-expansionrx-challenge-data/resolve/6b898ccc43d10d25b230fb09e22a6e30c30022b5/expansion_data_'
sources={
'train.csv':(base+'train.csv','c5214ad8c8a4d7d4d09082fcce24fe16c97a980a1e0873b91b8c8e474b79f6e4'),
'test.csv':(base+'test.csv','e21c0ef19795317216287e924e00ca3ef9388b7032a7fa4c7f27e2580372c85e'),
'biogen.csv':('https://raw.githubusercontent.com/molecularinformatics/Computational-ADME/b00df003de117ce9e5b381afd886095c5f2af2d5/ADME_public_set_3521.csv','2cfabc2667740c224487876c33b23124159ef43294e0f9e4d926cb6276c95a3b')}
def sha(p):return sha256(p.read_bytes()).hexdigest()
def check(fetch=False):
 for name,(u,h) in sources.items():
  p=raw/name
  if fetch and not p.exists():
   raw.mkdir(exist_ok=True)
   for url in [u,u.replace('6b898ccc43d10d25b230fb09e22a6e30c30022b5','main')]:
    try:
     b=urllib.request.urlopen(url,timeout=100).read()
     if sha256(b).hexdigest()!=h:raise ValueError('source changed')
     p.write_bytes(b);break
    except (OSError,ValueError) as e:print(name,str(e)[:90])
  if not p.exists() or sha(p)!=h:raise RuntimeError(f'Missing or altered source {name}. See SOURCES.md.')
if __name__=='__main__':check(True);print('all three file hashes match')
