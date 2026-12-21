"""Post-score check using a matched static Gaussian comparator."""
from aggregate import *
from scipy.special import ndtri
from scipy.stats import qmc
cache,folder,out=map(Path,sys.argv[1:])
download(cache);out.mkdir(exist_ok=True,parents=True)
cases=pd.read_csv(folder/'cases.csv')
info={s:inventory(cache,s) for s in ['davis','kiba']}
details=[];summ=[]
for s,h in info.items():
    X=h['values']
    if s=='davis':X=9.-np.log10(X)
    width=X.shape[1]
    raw=ndtri(qmc.Sobol(width,scramble=True,seed=741).random_base2(12).clip(1e-14,1-1e-14))
    shared=np.isin(h['seq'],info['kiba' if s=='davis' else 'davis']['seq'])
    method=np.zeros((len(X),4))
    for i,fold in enumerate(h['fold']):
        train=fold!=h['fold'];x=X[train];p=softmax(12*h['sim'][i,train])
        u=p@x;cov=((x-u).T*p)@(x-u)
        c=.9*cov+.1*np.diag(np.diag(cov))+1e-8*np.eye(len(u))
        q=raw@np.linalg.cholesky(c).T
        sims=np.vstack([u+q,u-q])
        plan=[choose(u,[])]
        plan+=finish(sims,np.full(len(sims),1./len(sims)),plan,15)
        for j,k in enumerate(budgets):
            y=X[i];loss=y.max()-y[plan[:k]].max();method[i,j]=loss
            details.append(dict(src=s,target=i,k=k,path='.'.join(map(str,plan[:k])),regret=loss,shared=int(shared[i])))
    for j,k in enumerate(budgets):
        v=cases[(cases.src==s)&(cases.k==k)]
        a=v.pivot(index='target',columns='arm',values='regret')
        a['blind_gauss']=method[:,j]
        for scope,which in [('all',np.ones(len(X),bool)),('exclusive',~shared),('shared',shared)]:
            for arm,base in [('gauss','blind_gauss'),('guard','greedy'),('smooth','greedy'),('guard','tree'),('guard','gauss'),('gauss','greedy')]:
                r=(a[arm]-a[base]).to_numpy()[which]
                summ.append(dict(src=s,k=k,subset=scope,n=len(r),arm=arm,base=base,
                    loss=a[arm].to_numpy()[which].mean(),ref=a[base].to_numpy()[which].mean(),delta=r.mean(),
                    wins=sum(r< -1.e-8),losses=sum(r>1.e-8),**ci(r,h['block'][which])))
write(out/'matched.csv',details);write(out/'contrasts.csv',summ)
