"""Audit B131-2 with stored measurements and orders. No production frontier code used.
The shell decoder projects in R^(3+n) using independent SVDs at every prefix.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
import json
import numpy as np
from scipy.special import betainc
from rdkit import Chem, rdBase
from threadpoolctl import threadpool_limits
from check_calendar import inputs
from replicate_multicentre import ROOT, table, reconstruct, gram, canonical, identity, edits_for

MC = ROOT/'results/multicentre'
FR = ROOT/'results/frontier'
POL = ('greedy','exchange','leading')
RULE = ('hard','uniform','minimax','student')
TOL = 1e-7


def rings(structures):
    """Use all ring N and O as steps. Count each NH by its shortest circular distance."""
    counts, state, vocab = [], [], {}
    for parent,_,site in structures:
        m = Chem.MolFromSmiles(parent)
        ring, = [list(c) for c in Chem.GetSymmSSSR(m) if len(c)>=9 and site in c]
        ids = [k for k in ring if m.GetAtomWithIdx(k).GetAtomicNum() in (7,8)]
        def token(k):
            atom = m.GetAtomWithIdx(k)
            if atom.GetAtomicNum()==8:
                return 'O'
            if atom.GetTotalNumHs()==1:
                return 'H'
            return '5' if atom.IsInRingSize(5) else 'N'
        assert token(site)=='H'
        window, size, center = [], len(ids), ids.index(site)
        for direction in (1,-1):
            slots = [(center+i*direction)%size for i in range(-3,4)]
            window.append(''.join(token(ids[i]) for i in slots))
        assert window[1]==window[0][::-1]
        # A position exactly halfway around an even ring is visited only once.
        distances = Counter(min((i-center)%size,(center-i)%size)
                            for i,k in enumerate(ids) if k!=site and token(k)=='H')
        counts.append([distances[d] for d in (3,2,1)])
        units = Counter((i,w[i:i+n]) for w in window for n in (1,2) for i in range(8-n))
        state.append({vocab.setdefault(k,len(vocab)):v for k,v in units.items()})
    Z = np.zeros((len(state),len(vocab)))
    for i,row in enumerate(state):
        for j,v in row.items():
            Z[i,j] = v
    Z /= np.linalg.norm(Z,axis=1,keepdims=True)
    H = np.array(counts,float)
    H /= np.maximum(np.linalg.norm(H,axis=1,keepdims=True),1)
    return H, Z@Z.T, Counter(map(str,counts))


def views(structures,original):
    H,S,hist = rings(structures)
    return {'shell':(None,H), 'state':(S,None), 'fingerprint':(original,None),
            'two_view':((original+S)/2,None),
            'three_view':((original+S+H@H.T)/3,None)}, dict(sorted(hist.items()))


def project(kernel,labels,order,query):
    """Per-prefix scores, pairwise residual lengths and observation norms."""
    K,H = kernel
    q, pair = query
    i,j = pair
    left,right = np.array(order).T
    dy = labels[left]-labels[right]
    if H is not None:
        X = H[left]-H[right]
    else:
        cov = K[np.ix_(left,left)]+K[np.ix_(right,right)]-K[np.ix_(left,right)]-K[np.ix_(right,left)]
        cross = K[np.ix_(q,left)]-K[np.ix_(q,right)]
        sq = K[q[i],q[i]]+K[q[j],q[j]]-2*K[q[i],q[j]]
    for n in range(1,9):
        if H is not None:
            M = np.column_stack((X[:n],.5*np.eye(n)))
            # Moore-Penrose solution for augmented features and orthogonal projection.
            inverse = np.linalg.pinv(M)
            fit = inverse@dy[:n]
            score = H[q]@fit[:3]
            margin = (H[q[i]]-H[q[j]])@fit[:3]
            residual = np.eye(n+3)-inverse@M
            distances = np.linalg.norm((H[q[i]]-H[q[j]])@residual[:3],axis=1)
            norm = np.linalg.norm(fit)
        else:
            C = cross[:,:n]
            V = C[i]-C[j]
            weights = np.linalg.solve(cov[:n,:n]+.25*np.eye(n),np.column_stack((dy[:n],V.T)))
            score = C@weights[:,0]
            margin = V@weights[:,0]
            distances = np.sqrt(np.maximum(sq-(V*weights[:,1:].T).sum(axis=1),0.))
            norm = np.sqrt(max(0.,dy[:n]@weights[:,0]))
        yield n,score,distances,norm,margin


def decode(kernel, labels, order, groups):
    sizes = np.array(list(map(len,groups)))
    q = np.concatenate(groups)
    membership = np.repeat(np.arange(len(groups)),sizes)
    i,j = np.array([pair for g in range(len(groups))
                    for pair in combinations(np.flatnonzero(membership==g),2)]).T
    div = sizes[membership]*(sizes[membership]-1)/2
    out = np.empty((len(q),8,4))
    out[:,:,1] = 1/sizes[membership,None]
    block = (membership[None,:]==np.arange(len(groups))[:,None]).astype(float)
    for n,score,d,norm,m in project(kernel,labels,order,(q,(i,j))):
        best = score>=np.array([max(score[membership==g]) for g in range(len(groups))])[membership]-TOL
        out[:,n-1,0] = best/(block@best)[membership]
        # A pair with zero residual and zero contrast is exchangeable.
        margin = m/norm if norm else np.zeros_like(m)
        A = np.hypot(d,margin)
        p = np.divide(A,A+d,out=np.full_like(A,.5),where=A+d>0)
        minimax = np.where(m>0,p,np.where(m<0,1-p,.5))
        ratio = np.divide(margin,A,out=np.zeros_like(A),where=A>0)
        student = .5+.5*np.sign(m)*betainc(.5,n/2,np.minimum(ratio**2,1))
        for slot,prob in ((2,minimax),(3,student)):
            left = np.bincount(i,prob,minlength=len(q))
            right = np.bincount(j,1-prob,minlength=len(q))
            out[:,n-1,slot] = (left+right)/div
    assert np.isfinite(out).all() and np.allclose(block@out.reshape(len(q),-1),1,atol=1e-12,rtol=0)
    gap = np.repeat([max(labels[g]) for g in groups],sizes)-labels[q]
    metrics = np.stack((gap,gap<=TOL),axis=-1)
    return q,out,np.einsum('gi,ibr,im->gbrm',block,out,metrics,optimize=True)


def compare(path, expected, columns=('regret','hit')):
    err, seen = 0.,set()
    for row in table(path):
        key = tuple(v for k,v in row.items() if k not in columns)
        assert key in expected and key not in seen, (path,key)
        seen.add(key)
        delta = float(np.max(np.abs(np.array(expected[key])-[float(row[k]) for k in columns])))
        if delta>err:
            err, worst = delta,key
    assert seen==set(expected), (path,len(seen),len(expected))
    assert err<1e-10, (path,err,worst,expected[worst])
    return {'rows':len(seen),'max_abs_error':err}


def development():
    path = FR/'development'
    active = {r['pair_id'] for r in table(ROOT/'results/model/series_sensitivity/out_of_series_predictions.csv')
              if r['model']=='chem_site'}
    data = [r for r in table(ROOT/'results/pairs/edits.csv')
            if r['source'] in ('2020_Townsend','2021_Kelly') and r['pair_id'] in active]
    counts = Counter(r['group_id'] for r in data)
    data = sorted([r for r in data if counts[r['group_id']]>=2],key=lambda r:r['pair_id'])
    idx = {r['pair_id']:i for i,r in enumerate(data)}
    assert len(idx)==2336
    structures,labels = reconstruct({},set(idx))
    structs = [structures[k] for k in idx]
    kernels,hist = views(structs,gram(structs))
    y = np.array([labels[k] for k in idx])
    menu,partners = defaultdict(lambda:defaultdict(list)),{}
    for i,r in enumerate(data):
        menu[r['protocol_id']][r['group_id']].append(i)
    assert len(menu)==55 and sum(map(len,menu.values()))==1094
    for by_group in menu.values():
        for ix in by_group.values():
            if len(ix)==2:
                partners[ix[0]]=ix[1]
    trials = defaultdict(list)
    for r in table(path/'orders.csv'):
        team,protocol,policy = r['target'],r['protocol'],r['policy']
        left = [idx[z] for z in r['order'].split()]
        assert len(set(left))==8 and set(r['order'].split())<=set(r['bank'].split())
        assert len({data[k]['backbone_id'] for k in left})==8
        assert all(data[k]['source']!=team for k in left)
        order = [(k,partners[k]) for k in left]
        groups = list(menu[protocol].values())
        for name,kernel in kernels.items():
            metrics = decode(kernel,y,order,groups)[2].mean(axis=(0,1))
            for i,rule in enumerate(RULE):
                trials[name,team,protocol,policy,rule].append(metrics[i])
    assert all(len(v)==8 for v in trials.values())
    protocols = {k:np.mean(v,0) for k,v in trials.items()}
    scores = defaultdict(list)
    for (v,t,_,p,r),a in protocols.items():
        scores[v,t,p,r].append(a)
    scores = {k:np.mean(v,0) for k,v in scores.items()}
    ratios = {}
    for name in kernels:
        def mean(t,r):
            return np.mean([scores[name,t,p,r][0] for p in POL])
        ratios[name,] = [max(mean(t,r)/mean(t,'uniform') for t in ('2020_Townsend','2021_Kelly')) for r in RULE]
    choice = min(kernels,key=lambda k:(ratios[k,][2],k))
    return dict(protocols=compare(path/'protocols.csv',protocols),scores=compare(path/'scores.csv',scores),
                criterion=compare(path/'criterion.csv',{k:[r[0],r[2],r[3],r[1]] for k,r in ratios.items()},
                                      ('hard','minimax','student','uniform')),
                selected=choice, worst_minimax_ratio={k[0]:float(v[2]) for k,v in ratios.items()},
                nh_321=hist)


def external_data():
    inv, G, y = inputs()  # Independent calendar source reconstruction
    gol = '2021_Golosov'
    structures,_ = reconstruct({k:r for k,r in inv.items() if r['source']!=gol},set())
    author = {k.strip():canonical(Chem.MolFromSmiles(v))
              for k,v in (r.values() for r in table(ROOT/'cache/jm0c01505_si_002.csv'))
              if k.strip() in ('2a','2b')}
    p, = set.intersection(*(set(edits_for(g)[0]) for g in author.values()))
    for g in author.values():
        structures[identity(gol+p+g,'o')] = (p,g,edits_for(g)[0][p][0])
    assert structures.keys()==inv.keys()
    kernels,hist = views([structures[k] for k in inv],G)
    return inv,kernels,y[0],hist


def schedules(rows,lookup):
    gol = '2021_Golosov'
    sources = [r['source'] for r in rows]
    dates = {r['target']:r['date'] for r in table(FR/'events/eligibility.csv')}
    assert set(sources)==set(dates)
    first = {r['cluster']:min(dates[s['source']] for s in rows if s['cluster']==r['cluster']) for r in rows}
    teams = np.array([r['cluster'] for r in rows])
    times = np.array([dates[s] for s in sources])
    mask = np.array(sources)!=gol
    def one(arm,cut,ref,test,orders):
        assert not set(teams[ref])&set(teams[test])
        assert not {rows[i]['flat'] for i in np.flatnonzero(ref)} & {rows[i]['flat'] for i in np.flatnonzero(test)}
        groups = defaultdict(list)
        for i in np.flatnonzero(test):
            groups[rows[i]['group_id']].append(i)
        for pol in POL:
            path = [(lookup[r['left']],lookup[r['right']]) for r in orders if r['policy']==pol]
            assert len(path)==8 and len({rows[i]['backbone'] for i,j in path})==8
            assert all(ref[i] and ref[j] and rows[i]['group_id']==rows[j]['group_id'] for i,j in path)
            yield (arm,cut,pol),path,list(groups.values())
    stored = table(MC/'reviewed/orders.csv')
    for team in sorted(set(teams[mask])):
        orders = [r for r in stored if r['arm']=='external' and r['held']==team]
        yield from one('external','all',mask & (teams!=team),teams==team,
                       sorted(orders,key=lambda r:int(r['cost'])))
    stored = table(MC/'recovered/sets.csv')
    yield from one('recovered','all',mask,~mask,[r for r in stored if r['cost']=='16'])
    stored = table(MC/'calendar/orders.csv')
    for end in sorted({r['end'] for r in stored}):
        orders = [r for r in stored if r['cost']=='16' and r['end']==end]
        yield from one('calendar',end,times<=end+'-12-31',np.array([first[t][:4]>end for t in teams]),
                       sorted(orders,key=lambda r:int(r['slot'])))
    stored = table(FR/'events/orders.csv')
    eligible = []
    for src,date in dates.items():
        test = np.array(sources)==src
        ref = times<date
        counts = Counter(rows[i]['group_id'] for i in np.flatnonzero(ref))
        backbones = {rows[i]['backbone'] for i in np.flatnonzero(ref) if counts[rows[i]['group_id']]==2}
        if len(backbones)>=8 and not set(teams[test])&set(teams[ref]):
            eligible.append(src)
            orders = [r for r in stored if r['target']==src]
            yield from one('events','all',ref,test,sorted(orders,key=lambda r:int(r['slot'])))
    assert set(eligible)=={gol,'2024_Thorpe'}


def transfer():
    inv,kernels,y,hist = external_data()
    keys = list(inv)
    rows = list(inv.values())
    lookup = {key:i for i,key in enumerate(inv)}
    result = defaultdict(dict)
    curves = defaultdict(lambda:defaultdict(lambda:defaultdict(lambda:defaultdict(list))))
    jobs = 0
    for base,order,groups in schedules(rows,lookup):
        jobs += 1
        for view,k in kernels.items():
            q,prob,metrics = decode(k,y,order,groups)
            if view in ('shell','fingerprint'):
                for i,ix in enumerate(q):
                    r = rows[ix]
                    for j,value in enumerate(prob[i,:,2]):
                        key = base+(view,r['cluster'],r['group_id'],keys[ix],str(2*j+2))
                        result['probabilities'][key] = float(value)
            for i,g in enumerate(groups):
                r = rows[g[0]]
                t,s,b = r['cluster'],r['source'],r['backbone']
                for h,rule in enumerate(RULE):
                    if rule=='uniform' and (view!='fingerprint' or base[2]!='leading'):
                        continue
                    key = base+(view,rule)
                    curves[key][t][s][b].append(metrics[i,:,h])
                    if (view,rule)==('shell','minimax'):
                        for j,obs in enumerate(metrics[i,:,h]):
                            result['primary_menus'][key+(t,s,b,r['group_id'],str(2*j+2))] = obs
    for key,by_team in curves.items():
        teams = []
        for t,papers in by_team.items():
            a = np.mean([np.mean([np.mean(v,0) for v in backbones.values()],0)
                         for backbones in papers.values()],0)
            result['teams'][key+(t,)] = a.mean(0)
            teams.append(a)
        by_budget = np.mean(teams,0)
        for i,values in enumerate(by_budget):
            result['budgets'][key+(str(2*i+2),)] = values
        result['estimates'][key] = by_budget.mean(0)
        if key[-2:] in (('shell','minimax'),('fingerprint','hard'),('fingerprint','uniform')):
            result['primary'][key] = by_budget.mean(0)
    comparison = {k:compare(FR/'transfer'/(k+'.csv'),v,('probability',) if k=='probabilities'
                            else ('regret','hit')) for k,v in sorted(result.items())}
    summary = {}
    for (arm,cut,pol,view,rule),obs in result['primary'].items():
        block = summary.setdefault(arm if cut=='all' else arm+'_'+cut,{})
        if rule=='minimax' or pol=='leading':
            block[pol if rule=='minimax' else rule] = dict(zip(('regret','hit'),map(float,obs)))
    return dict(order_replays=jobs, comparison=comparison, nh_321=hist, primary=summary)


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,required=True)
    dest = parser.parse_args().out
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    with rdBase.BlockLogs(),threadpool_limits(1):
        record = dict(development=development(),transfer=transfer())
        assert record['development']['selected']=='shell'
    dest.parent.mkdir(parents=True,exist_ok=True)
    dest.write_text(json.dumps(record,indent=2,sort_keys=True)+'\n')
    print(dest.read_text())
