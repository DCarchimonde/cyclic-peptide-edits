"""Independent small-graph solver. No reads or upstream package required at design time."""
from itertools import combinations
import numpy as np
from scipy.special import ndtr
from scipy.sparse.csgraph import connected_components
from scipy.linalg import block_diag

def primary(z):
    best=z>=z.max()-1e-7
    return best/best.sum()

def positive_normal(delta,sd):
    z=delta/sd
    return max(0.,sd*np.exp(-.5*z*z)/np.sqrt(2*np.pi)+delta*ndtr(z))

def assemble(menus,weights,products,C,mu,sigma):
    """Build one projection model per connected set of menus, using shared products."""
    itemsets=[{products[j] for j in m} for m in menus]
    graph=np.array([[not x.isdisjoint(y) for x in itemsets] for y in itemsets])
    nc,cc=connected_components(graph,directed=False)
    output=[]
    for k in range(nc):
        selected=np.where(cc==k)[0]
        runs=[menus[i] for i in selected]
        flat=np.concatenate(runs)
        reps={}
        for i in flat:reps.setdefault(products[i],i)
        master=np.array(list(reps.values()))
        n=len(master)
        code={key:i for i,key in enumerate(reps)}
        mapped=np.array([code[products[i]] for i in flat])
        H=block_diag(*[np.eye(len(m))-1./len(m) for m in runs])
        evaluate=np.linalg.lstsq(H@np.eye(n)[mapped],np.eye(len(flat)),rcond=None)[0]
        U=evaluate@C[np.ix_(flat,flat)]@evaluate.T
        mean=evaluate@mu[flat]
        views=[]
        for j,m in zip(selected,runs):
            pos=np.asarray([code[products[i]] for i in m])
            views.append((m,pos,weights[j],primary(mu[m])))
        # Store direct conditioning, Gaussian gain and projected coverage scores.
        candidates=[]
        for amount in (0,*range(2,n+1)):
            for group in combinations(range(n),amount):
                if amount:
                    D=np.eye(n)[list(group)[1:]]-np.eye(n)[group[0]]
                    update=U@D.T@np.linalg.inv(D@U@D.T)
                    explained=update@D@U
                else:
                    D=np.zeros((0,n));update=np.zeros((n,0));explained=np.zeros_like(U)
                gain=0.
                score={(policy,e):0. for policy in ('complete','exposure','safe') for e in [0.,.01,.05]}
                for m,idx,w,prior in views:
                    for u,v in combinations(idx,2):
                        sd=sigma*np.sqrt(max(0.,explained[u,u]+explained[v,v]-explained[u,v]-explained[v,u]))
                        if sd>0:
                            gain+=w/(len(m)-1)*positive_normal(-abs(mean[u]-mean[v]),sd)
                    active=[i for i,t in enumerate(idx) if t in group]
                    if len(active)<2:continue
                    for e in [0.,.01,.05]:
                        score['complete',e]+=w*int(len(active)==len(m))
                        score['exposure',e]+=w*sum(prior[active])
                        for i in active:
                            a=m[i]
                            vals=[]
                            for j in active:
                                if i==j: continue
                                b=m[j]
                                sd=sigma*np.sqrt(C[a,a]+C[b,b]-2*C[a,b])
                                vals.append(positive_normal(mu[b]-mu[a]-2*e,sd))
                            score['safe',e]+=w*prior[i]*max(vals)
                score['direct',0.]=gain
                ids=tuple(master[list(group)])
                candidates.append((ids,score,(views,master,mean,ids,update,D)))
        output.append(candidates)
    return output

def decode(draws,y,mode,e,archive):
    loss=hit=0.
    for views,master,mean,ids,update,D in draws:
        # The observed vector exposes only selected product values.
        observed={k:y[k] for k in ids}
        prediction=mean.copy()
        if mode=='direct' and ids:
            raw=np.array(list(observed.values()))
            prediction+=update@(raw[1:]-raw[0]-D@mean)
        for m,index,w,p in views:
            if mode=='direct':final=primary(prediction[index])
            else:
                final=p.copy()
                chosen=[i for i,j in enumerate(master[index]) if j in observed]
                if len(chosen)>=2:
                    v={i:observed[master[index[i]]] for i in chosen}
                    best=max(chosen,key=v.get)
                    for i in chosen:
                        if archive:
                            lower=v[best]-e
                            move=v[i]+e<lower
                        else:
                            move=round(100*(v[best]-v[i]))>round(200*e)
                        if move:
                            final[best]+=p[i];final[i]=0.
            truth=y[m]
            loss+=w*((truth.max()-truth)@final)
            hit+=w*((truth>=truth.max()-1e-7)@final)
    return loss,hit

def allocate_menu_sets(menus,weights,products,K,mu,sigma,archive):
    parts=assemble(menus,weights,products,K+.125*np.eye(len(K)),mu,sigma)
    models=[('direct',0.)]+[(k,e) for e in (0.,.01,.05) for k in ('safe','complete','exposure')]
    for name,e in models:
        choices={0:(0.,(),())}
        for comp in parts:
            table={}
            for n,(v,taken,draws) in choices.items():
                for ids,score,read in comp:
                    size=n+len(ids)
                    if size>16:continue
                    candidate=(v+score[name,e],tuple(sorted((*taken,*ids))),(*draws,read))
                    old=table.get(size)
                    if old is None or candidate[0]>old[0]+1e-12 or (abs(candidate[0]-old[0])<=1e-12 and candidate[1]<old[1]):
                        table[size]=candidate
            choices=table
        for cap in range(2,17,2):
            v=max(t[0] for n,t in choices.items() if n<=cap)
            n=min(n for n,t in choices.items() if n<=cap and t[0]>=v-1e-12)
            val,selected,profile=choices[n]
            yield name,e,cap,selected,val,lambda y,pr=profile,k=name,rad=e:decode(pr,y,k,rad,archive)
