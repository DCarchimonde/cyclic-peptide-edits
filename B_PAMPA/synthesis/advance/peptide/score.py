"""Score fixed choices. The fallback when entries are missing was added after unmasking."""
from plan import *
from fractions import Fraction as F

def check_fraction():
    # Upper certificate for unique leaders. Full-group sampling attains it even for general priors.
    vals=[]
    for M in itertools.product(*[range(4)]*5, range(6)):
        if sum(M)>12:continue
        vals.append(sum(F(max(m-1,0),2) for m in M[:5])+2*F(max(M[5]-1,0),4))
    assert max(vals)==4
    assert F(3,7)*F(4,5)+F(4,7)*F(2,5)==F(4,7)
    return len(vals)

def readout(pdf,names):
    table={}
    with fitz.open(pdf) as doc:
        page=doc[41]
        words=page.get_text('words')
        for x,y,_,_,tag,*_ in words:
            if tag not in names:continue
            a=[w[4] for w in words if w[0]>624 and abs(w[1]-y)<1.]
            assert tag not in table
            if a==['N/A']:
                table[tag]=(np.nan,np.nan)
            else:
                assert len(a)==3 and a[1]=='±'
                table[tag]=(float(a[0]),float(a[2]))
    assert set(table)==names
    assert {k for k,v in table.items() if np.isnan(v[0])}=={'morti08','morti02','morti14','morti05','morti11'}
    return table

def plans(g,mode,prior):
    n=len(g['names'])
    if mode=='prior':return [(1.,[])]
    if mode=='fair':
        # The harmless singleton in 4/7 of draws is uniform in a skipped triple.
        solo=4/35 if n==3 else 0.
        return [(4/7,list(range(n))),(1.-4/7-solo,[])]+[(solo/n,[i]) for i in range(n)]
    if mode in ['gain','forest','pair','whole','top_two']:return [(1.,g[mode])]
    if mode=='challenger':
        return [(1./(n-1),[g['leader'],i]) for i in range(n) if i!=g['leader']]
    if mode in ['uniform_pair','permute_gain','permute_forest']:
        k=2 if mode=='uniform_pair' else len(g[mode[8:]])
        return [(1./math.comb(n,k),list(v)) for v in itertools.combinations(range(n),k)]
    if mode=='full':return [(1.,list(range(n)))]
    raise ValueError(mode)

def evaluate(y,e,p,schedule):
    assert abs(sum(u for u,_ in schedule)-1)<1e-9
    n=len(y);d=np.zeros(n)
    count,usable,partial=0.,0.,0.
    for u,S in schedule:
        obs=[j for j in S if np.isfinite(y[j])]
        count+=u*len(S);usable+=u*len(obs)
        if len(obs)<2:continue
        j=max(obs,key=lambda i:y[i])
        for i in obs:
            assert y[j]>=y[i]
            d[j]+=u*p[i];d[i]-=u*p[i]
            if len(S)<n:partial+=u*p[i]*(y[j]-y[i])
    assert np.max(np.abs(d[~np.isfinite(y)]),initial=0)==0
    assert abs(d.sum())<1e-9
    obs=np.isfinite(y)
    gain=d[obs]@y[obs]
    assert gain>=-1e-9
    dev=np.abs(d[obs])@e[obs]
    regret=y.max()-(p+d)@y if obs.all() else np.nan
    return dict(attempts=count,reported=usable,gain=gain,extra=partial,floor=gain-dev,regret=regret),d

def run(pdf,out):
    obtain(pdf)
    counts=check_fraction()
    print('Feasible count vectors',counts)
    H=json.loads((BASE/'plans/seal.json').read_text())
    assert H['code']==sha(BASE/'order.py') and H['order_rule']==sha(BASE/'ORDER.md')
    allrows=[];contrasts=[]
    for r in [2,4,6]:
        path=BASE/f'plans/r{r}.json'
        assert sha(path)==H[str(r)]['plan']
        spec=json.loads(path.read_text())
        assert spec['code']==sha(BASE/'plan.py') and spec['protocol']==sha(BASE/'PROTOCOL.md')
        targets={k for g in spec['groups'] for k in g['names']}
        report=readout(pdf,targets)
        for prior in ['id','mass'] if r==2 else ['id']:
            for idx,g in enumerate(spec['groups']):
                y,e=np.array([report[k] for k in g['names']]).T
                p=np.eye(len(y))[g['leader']] if prior=='id' else np.ones(len(y))/len(y)
                shift={}
                for mode in ['prior','gain','forest','pair','whole','top_two','challenger','uniform_pair','fair','full']+(['permute_gain','permute_forest'] if prior=='mass' else []):
                    schedule=plans(g,mode,prior)
                    row,d=evaluate(y,e,p,schedule)
                    allrows.append(dict(radius=r,prior=prior,group=idx+1,plan=mode,**row))
                    shift[mode]=d
                obs=np.isfinite(y)
                for a,b in [('forest','gain'),('forest','whole'),('gain','whole'),('fair','gain')]:
                    d=(shift[a]-shift[b])[obs]
                    mean=d@y[obs];half=np.abs(d)@e[obs]
                    contrasts.append(dict(radius=r,prior=prior,group=idx+1,improvement=a+'_minus_'+b,gain=mean,lower=mean-half,upper=mean+half))
    out.mkdir(exist_ok=True,parents=True)
    frames=pd.DataFrame(allrows)
    s=frames.groupby(['radius','prior','plan'],sort=False).agg(attempts=('attempts','sum'),reported=('reported','sum'),gain=('gain','mean'),extra=('extra','mean'),floor=('floor','mean'),full_groups=('regret','count'),observed_regret=('regret','mean')).reset_index()
    assert np.allclose(s.attempts,np.select([s.plan=='prior',s.plan=='full'],[0,20],12)) and (s.full_groups==3).all()
    assert np.allclose(s[s.plan=='fair'].gain.to_numpy(),(s[s.plan=='full'].gain*4/7).to_numpy())
    print(s.round(5).to_string(index=False))
    C=pd.DataFrame(contrasts)
    d=C.groupby(['radius','prior','improvement'],sort=False)[['gain','lower','upper']].mean().reset_index()
    for f,t in [('group',frames),('means',s),('intervals',C),('contrasts',d)]:
        t.to_csv(out/(f+'.csv'),index=False,lineterminator='\n',float_format='%.12g')
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--pdf',type=Path,required=True);a.add_argument('--out',type=Path,required=True)
    args=a.parse_args();run(args.pdf,args.out)
