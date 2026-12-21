"""Read hash-pinned, archived kinase assay matrices. Never execute serialized input."""
from pathlib import Path
from hashlib import sha256
from urllib.request import urlopen
import json,pickletools
import numpy as np
from scipy.sparse.csgraph import connected_components
from sklearn.feature_extraction.text import CountVectorizer
from sklearn.metrics.pairwise import cosine_similarity
from rdkit import Chem,RDLogger
BASE=Path(__file__).resolve().parent
REV='a546a8433a6822e958f36171c4356ad6f414d623'
def checksum(f):return sha256(f.read_bytes()).hexdigest()
def download(dest):
    for k,v in json.loads((BASE/'inputs.json').read_text()).items():
        p=dest/k;p.parent.mkdir(exist_ok=True,parents=True)
        if not p.exists():
            for rev in (REV,'master'):
                try:
                    with urlopen(f'https://raw.githubusercontent.com/hkmztrk/DeepDTA/{rev}/data/{k}',timeout=60) as r:data=r.read()
                    if sha256(data).hexdigest()==v:
                        p.write_bytes(data);break
                except OSError:continue
        assert p.exists() and checksum(p)==v,(p,v)
def unique(xs):
    return np.array(sorted({x:i for i,x in reversed(list(enumerate(xs)))}.values()))
def matrix(p):
    # In these two pinned NumPy protocol-2 files BINSTRING is the row-major f64 buffer.
    # pickletools extracts its bytes without importing objects from the archive.
    payload=[arg for op,arg,_ in pickletools.genops(p.read_bytes()) if op.name=='BINSTRING']
    assert len(payload)==1
    return np.frombuffer(payload[0].encode('latin1'),dtype='<f8')
def inventory(dest,src):
    RDLogger.DisableLog('rdApp.*')
    f=dest/src
    seq=list(json.loads((f/'proteins.txt').read_bytes()).values())
    sm=[Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in json.loads((f/'ligands_can.txt').read_bytes()).values()]
    z=matrix(f/'Y').reshape(len(sm),len(seq)).T
    targets=unique(seq);cols=unique(sm)
    m=np.isfinite(z[targets][:,cols])
    if src=='kiba':
        sel=[];active=np.ones(len(m),bool)
        for _ in range(32):
            counts=m[active].sum(0);counts[sel]=-1
            j=int(np.argmax(counts));sel.append(j);active &= m[:,j]
        targets=targets[active];cols=cols[sel]
    assert np.isfinite(z[targets][:,cols]).all()
    ss=[seq[i] for i in targets];lig=[sm[j] for j in cols]
    vec=CountVectorizer(analyzer='char',ngram_range=(3,3),lowercase=False).fit_transform(ss)
    k=cosine_similarity(vec)
    n,c=connected_components(k>=.6,directed=False)
    totals=np.zeros(5,int);fold=np.zeros(len(ss),int)
    for h in np.argsort(-np.bincount(c),kind='stable'):
        a=totals.argmin();totals[a]+=sum(c==h);fold[c==h]=a
    assert min(totals)>0 and k[fold[:,None]!=fold[None,:]].max()<.6
    return dict(src=src,shape=z.shape,seq=ss,lig=lig,targets=targets,cols=cols,fold=fold,block=c,
        sim=k,values=z[targets][:,cols].copy(),target_unique=len(set(seq)),ligand_unique=len(set(sm)))
if __name__=='__main__':
    import sys
    p=Path(sys.argv[1]);download(p)
    for src in ('davis','kiba'):
        u=inventory(p,src)
        print(src,u['values'].shape,len(set(u['block'])),np.bincount(u['block']).max(),np.bincount(u['fold']))
