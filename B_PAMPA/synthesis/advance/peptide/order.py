"""Radius-four and radius-six models fixed after observing structural ties only."""
from plan import *
from rdkit.Chem import rdFingerprintGenerator

def run(pdf,out):
    out.mkdir(parents=True,exist_ok=True)
    meta={}
    for r in [2,4,6]:
        def kernel(s):
            gen=rdFingerprintGenerator.GetMorganGenerator(radius=r,includeChirality=True,fpSize=2048)
            T=[gen.GetFingerprintAsNumPy(Chem.MolFromSmiles(g)) for g in s]
            bits=np.asarray(T,float)
            joints=bits@bits.T
            n=bits.sum(axis=1)
            meta[r]=dict(unique_bits=[len(set(v.tobytes() for v in T[-20:][i:i+k])) for i,k in [(0,3),(3,3),(6,3),(9,3),(12,3),(15,5)]])
            return joints/(n[:,None]+n[None,:]-joints)
        fd.kernel=kernel
        make(pdf, out/('r%d.json'%r))
        meta[r]['plan']=sha(out/('r%d.json'%r))
    assert meta[2]['plan']==sha(BASE/'lock.json')
    meta['code']=sha(BASE/'order.py')
    meta['order_rule']=sha(BASE/'ORDER.md')
    (out/'seal.json').write_text(json.dumps(meta,indent=2)+'\n')
    print(meta)
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--pdf',type=Path,required=True);a.add_argument('--out',type=Path,required=True)
    args=a.parse_args();run(args.pdf,args.out)
