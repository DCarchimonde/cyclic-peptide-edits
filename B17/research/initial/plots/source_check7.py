"""Optional independent outcome and threshold audit from cached public sources.
Run python -B plots/source_check7.py B_PAMPA [--bio-cache PATH --panel-cache PATH].
Use the S25–31 overlay and original input caches. This script does not fit policies or fetch files.
"""
from pathlib import Path
from collections import defaultdict,Counter
from decimal import Decimal as D,getcontext
from hashlib import sha256
from functools import lru_cache
import argparse,csv,io,json,pickletools,re
import numpy as np
import openpyxl
from rdkit import Chem,RDLogger
from threadpoolctl import threadpool_limits
getcontext().prec=42
RDLogger.DisableLog('rdApp.*')
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('B_PAMPA',type=Path)
parser.add_argument('--bio-cache',type=Path)
parser.add_argument('--panel-cache',type=Path)
args=parser.parse_args()
bio=args.bio_cache or args.B_PAMPA/'runs/bio'
panel=args.panel_cache or args.B_PAMPA/'runs/general'
g=args.B_PAMPA/'synthesis/general'
f7=Path(__file__).resolve().parents[1]/'data/f7'
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as h:
        yield from csv.DictReader(h,delimiter='\t' if p.suffix=='.tab' else ',')
def checked(p,h):
    b=p.read_bytes()
    assert sha256(b).hexdigest()==h,p
    return b
def close(a,b):
    assert np.isclose(float(a),float(b),atol=2e-10,rtol=2e-9),(a,b)
def first(values):
    z={}
    for i,v in enumerate(values):z.setdefault(v,i)
    return list(z.values())
def canonical(s):return Chem.MolToSmiles(Chem.MolFromSmiles(s),isomericSmiles=True)
def response(r,src):
    if src=='bace':return D(r['pIC50'])
    y=D(r['Y'])
    if src in ('micro','hep'):return -(y+(1+y*y).sqrt()).ln()
    return -y if src=='ppbr' else y
blocks={};loss={}
def score(src,k,i,arm,y,idx,block):
    key=(src,k,i,arm)
    assert key not in loss and blocks.setdefault((src,i),block)==block
    assert idx and len(set(idx))==len(idx) and min(idx)>=0 and max(idx)<len(y)
    gap=max(y)-max(y[j] for j in idx)
    loss[key]=gap
    return gap
def scaffolds():
    m=json.loads((g/'bio/frozen/manifest.json').read_text())
    for src,(fn,h) in m['sources'].items():
        checked(bio/fn,h)
        r=list(rows(bio/fn))
        task=src+'_scaffold'
        menus=json.loads(checked(g/'bio/frozen'/(task+'.json'),m['tasks'][task]['sha']))
        for plan in ['mix0','whole','two']:
            assert sum(len(v[plan]) for v in menus)==2*len(menus)
        for i,v in enumerate(menus):
            y=[response(r[j],src) for j in v['idx']]
            assert len(v['whole']) in (0,len(y)) and v['two']==[0,1]
            for plan in ['mix0','whole','two']:
                assert not v[plan] or 0 in v[plan]
                score(src,0,i,'flex' if plan=='mix0' else plan,y,v[plan] or [0],i)
        print(src,len(menus),'scaffolds')
def deepdta(src):
    data=panel/'data'/src
    sha=json.loads((g/'panel/inputs.json').read_text())
    read=lambda k:checked(data/k,sha[src+'/'+k])
    seq=list(json.loads(read('proteins.txt')).values())
    mol=[canonical(s) for s in json.loads(read('ligands_can.txt')).values()]
    # Read only raw float bytes, never deserialize executable objects.
    buf,=[x.encode('latin1') for op,x,_ in pickletools.genops(read('Y')) if op.name=='BINSTRING']
    a=np.frombuffer(buf,dtype='<f8').reshape(len(mol),len(seq))
    t,c=first(seq),first(mol)
    if src=='kiba':
        selected=[]
        for j in range(32):
            counts=np.isfinite(a[c,:][:,t]).sum(axis=1)
            m=c[int(np.argmax(counts))]
            c.remove(m);selected.append(m)
            t=[i for i in t if np.isfinite(a[m,i])]
        c=selected
    ref=json.loads((g/'panel/out/manifest.json').read_text())[src]
    assert c==ref['columns'] and [len(t),len(c)]==ref['panel']
    orig={int(r['target']):int(r['original']) for r in rows(g/'panel/out/targets.csv') if r['src']==src}
    assert [orig[i] for i in range(len(t))]==t
    # Rebuild the target blocks with integer trimer counts and exact 3/5 cutoff.
    counts=[Counter(seq[i][j:j+3] for j in range(len(seq[i])-2)) for i in t]
    vocab={w:j for j,w in enumerate(sorted({w for r in counts for w in r}))}
    z=np.zeros((len(t),len(vocab)))
    for i,r in enumerate(counts):
        for w,n in r.items():z[i,vocab[w]]=n
    product=z@z.T
    neighbor=25*(product**2)>=9*np.outer(product.diagonal(),product.diagonal())
    nc=0
    for i in range(len(t)):
        if (src,i) in blocks:continue
        todo=[i];blocks[src,i]=nc
        while todo:
            q=todo.pop()
            for j in np.flatnonzero(neighbor[q]):
                if (src,j) not in blocks:
                    blocks[src,j]=nc;todo.append(j)
        nc+=1
    assert nc==ref['blocks']
    mat=a[c,:][:,t].T
    assert np.isfinite(mat).all()
    return [[kinval(src,str(x)) for x in r] for r in mat]
@lru_cache(None)
def kinval(src,s):
    v=D(s)
    return 9-v.log10() if src=='davis' else v
def pkis():
    doc=openpyxl.load_workbook(io.BytesIO(checked(panel/'kin2','48ead22a1f860cd0d5096fa87d5acd329f722fe8d65e693bb0be682a333e2a2c')),data_only=True,read_only=True)
    it=doc.worksheets[0].values
    names=next(it)[7:]
    prefix=[re.split(r'[- _(]',str(s).upper())[0] for s in names]
    data={}
    for row in it:
        if row[3]:data.setdefault(canonical(row[3]),row[7:])
    doc.close()
    assert (len(data),len(prefix),len(set(prefix)))==(640,406,385)
    for i,n in enumerate(prefix):blocks['pkis',i]=list(dict.fromkeys(prefix)).index(n)
    return [[D(str(v)) for v in z] for z in zip(*data.values())]
def kinases():
    m={s:deepdta(s) for s in ('davis','kiba')}
    m['pkis']=pkis()
    for src,mat in m.items():print(src,len(mat),'profiles',len(mat[0]),'compounds')
    for p in ['panel/out/cases.csv','panel/post/matched.csv','independent/out/cases.csv']:
        for r in rows(g/p):
            src=r.get('src','pkis');arm=r.get('arm','static741')
            if arm not in ('gauss','static741','guard','greedy'):continue
            k=int(r['k']);i=int(r.get('target',r.get('assay')))
            idx=list(map(int,r['path'].split('.')))
            assert len(idx)==k
            block=int(r['block']) if 'block' in r else blocks[src,i]
            val=score(src,k,i,arm,m[src][i],idx,block)
            close(r['regret'],val)
            if 'hit' in r: assert int(float(r['hit']))==int(val==0)
def key(r):return r['src'],int(r['k']),r['A'],r['B']
def load(name):return rows(f7/(name+'.csv'))
def thresholds():
    by=defaultdict(dict)
    delta=D(0)
    for r in load('paired'):
        s,k,u,v=key(r);i=int(r['i'])
        x,y=loss[s,k,i,u],loss[s,k,i,v]
        a,b=D(r['regret_A']),D(r['regret_B'])
        assert i not in by[key(r)] and blocks[s,i]==int(r['block'])
        assert (x==0,y==0,x<y,x>y)==(a==0,b==0,a<b,a>b)
        close(a,x);close(b,y)
        delta=max(delta,abs(a-x),abs(b-y))
        by[key(r)][i]=(a,b,x,y)
    print('paired',sum(map(len,by.values())),'maximum absolute source deviation',delta)
    intervals=defaultdict(list)
    for r in load('intervals'):
        intervals[key(r)].append((D(r['start']),D(r['stop']),int(r['difference_count'])))
    bands={key(r):r for r in load('bands')}
    areas={key(r):r for r in load('areas')}
    assert set(by)==set(bands)==set(areas) and len(by)==46
    summary=Counter(); altered=[]
    for z,items in by.items():
        src,k,u,v=z
        n=len(items);assert set(items)==set(range(n))
        a,b,x,y=zip(*items.values());cr=areas[z];br=bands[z]
        assert n==int(cr['n'])==int(br['n'])
        def ledger(p,q,archive):
            cut=sorted(set(p+q)|{D(0)})
            s=[sum(t<=h for t in p)-sum(t<=h for t in q) for h in cut]
            assert s[-1]==0
            seg=list(zip(cut,cut[1:],s))
            if archive:assert seg==intervals[z],z
            mean=sum(p)-sum(q)
            sign=-1 if mean>0 else 1
            assert cr['better']==('A' if mean<0 else 'B' if mean>0 else 'tie')
            assert (s[0],min(s),max(s))==tuple(int(cr[i]) for i in ['exact_diff','min_diff','max_diff']),z
            d=[(q[i]-p[i])*sign for i in range(n)]
            pos=sum(max(t*sign,0)*(r-l) for l,r,t in seg)
            neg=sum(max(-t*sign,0)*(r-l) for l,r,t in seg)
            win=sum(max(i,0) for i in d)
            lose=sum(max(-i,0) for i in d)
            for name,val in dict(pos=pos,neg=neg,win=win,loss=lose,cancel=win-pos).items():close(cr[name],val/n)
            for name,num,den in [('personal',win,lose),('shared',pos,neg)]:
                if num==den==0: assert cr[name] in ('inf','na','tie','NA','nan','undefined','')
                elif not den: assert cr[name]=='inf'
                else:close(cr[name],num/den)
            return s
        s=ledger(a,b,True)
        orig=ledger(x,y,False)
        if s!=orig:altered.append(z)
        hA=x.count(0);hB=y.count(0)
        nd=dict(hitA=hA,hitB=hB,hit_difference=(hA-hB)/n,Aonly=sum(i==0<j for i,j in zip(x,y)),
                Bonly=sum(j==0<i for i,j in zip(x,y)),same=sum(i==j for i,j in zip(x,y)),
                strictly_better=sum(i<j for i,j in zip(x,y)),strictly_worse=sum(i>j for i,j in zip(x,y)),
                maxgap=max(x+y),avgA=sum(x)/n,avgB=sum(y)/n,range_low=min(s)/n,range_high=max(s)/n)
        for name,val in nd.items():close(br[name],val)
        if hA!=hB and (hA-hB)*(sum(x)-sum(y))>0:summary['opposing']+=1
        summary['crossing' if min(s)<0<max(s) else 'A' if max(s)>0 else 'B' if min(s)<0 else 'tie']+=1
        resample([blocks[src,i] for i in items],a,b,br)
    assert not altered and len(by)==46 and len(loss)==15215
    print('signs',summary,'intervals',sum(map(len,intervals.values())),'different source grid lengths',altered)
def resample(blocks,a,b,r):
    # Rebuild crossing counts by accumulating separate histograms at unique knots.
    g=sorted(set(blocks));u=sorted(set(a+b)|{D(0)})
    h=np.zeros((len(g),len(u)));size=np.zeros(len(g))
    for k,v,w in zip(blocks,a,b):
        j=g.index(k);size[j]+=1
        h[j,u.index(v)]+=1;h[j,u.index(w)]-=1
    assert int(r['blocks'])==len(g)
    probs=np.full(len(g),1./len(g))
    rng=np.random.default_rng(92817)
    rates=[];sup=[]
    for _ in range(10):
        weights=rng.multinomial(len(g),probs,size=1000)
        c=np.cumsum(weights@h,axis=1)/(weights@size)[:,None]
        rates.extend(c[:,0]);sup.extend(np.abs(c-h.sum(0).cumsum()/sum(size)).max(1))
    close(r['hit_lo'],np.percentile(rates,2.5));close(r['hit_hi'],np.percentile(rates,97.5))
    close(r['radius'],np.percentile(sup,95))
if __name__=='__main__':
    with threadpool_limits(limits=1):
        scaffolds();kinases();thresholds()
    print('PASS source maxima, recorded gaps, threshold signs, slope ratios and paired resampling')
