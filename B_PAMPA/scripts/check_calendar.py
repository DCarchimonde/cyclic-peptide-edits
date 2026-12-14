"""Independent calendar replay using saved order IDs, direct ridge solves, and source values."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from pathlib import Path
import json
import numpy as np
from rdkit import Chem, rdBase
from threadpoolctl import threadpool_limits
from pair_chemistry import canonical, edits_for, identity, ROOT
from replicate_multicentre import table, checksum, reconstruct, gram, LOCK

BASE = LOCK.parent/'calendar'
AUD = ROOT/'audits/external'
COSTS = list(range(2,17,2))


def inputs():
    inv = {r['pair_id']:r for r in table(LOCK/'inventory.csv')
           if r['role']=='eligible' and r['source']!='2018_Kaneda'}
    structures, archive = reconstruct(inv,set())
    # Recover the independently adjudicated Golosov graphs by matching compound labels.
    src = '2021_Golosov'
    path = ROOT/'cache/jm0c01505_si_002.csv'
    assert checksum(path)=='aeb695671126b0d3ec0901e278d6d9e22ef279597f4b1f895bd9b090afa3b986'
    author = {k.strip():canonical(Chem.MolFromSmiles(v)) for k,v in
              (r.values() for r in table(path)) if k.strip() in ('2a','2b')}
    parent, = set(edits_for(author['2a'])[0]) & set(edits_for(author['2b'])[0])
    raw = {}
    with (ROOT/'data/raw/litefold_pampa.jsonl').open() as lines:
        for line in lines:
            r = json.loads(line)['row']
            if r['Source']==src:
                raw[r['Original_Name_in_Source_Literature'].split('.')[-1]] = float(r['PAMPA'])
    for label,v in sorted(author.items(),key=lambda z:identity(src+parent+z[1],'o')):
        edits,b = edits_for(v)
        key = identity(src+parent+v,'o')
        flat = Chem.MolToSmiles(Chem.MolFromSmiles(b),isomericSmiles=False)
        inv[key] = dict(cluster=src,source=src,variant=label,group_id=identity(src+parent,'m'),
                        backbone=identity(b,'b'),flat=identity(flat,'flat'))
        structures[key] = parent,v,edits[parent][0]
        archive[key] = raw[label]
    # Read full precision directly from the adjudication files.
    ch = json.loads((AUD/'chugai/dp_pair.json').read_text())
    ba = json.loads((AUD/'barlow/barlow_check.json').read_text())
    full = {r['id']:r['Pe'] for r in ch.values() if isinstance(r,dict)}
    full.update({str(r['record']):r['papp_micro_cm_s']*1e-6 for r in ba['rows']})
    full.update({r['id']:float(r['mean_or_value'])*1e-6 for r in
                 table(AUD/'leeroux/record_check.tsv') if r['parent_id']=='2289'})
    precision = {k:np.log10(full[v['variant']]) if v['variant'] in full else archive[k]
                 for k,v in inv.items()}
    return inv, gram(structures.values()), np.array([[f[k] for k in inv] for f in (archive,precision)])


def run():
    inv,K,Y = inputs()
    index = {key:i for i,key in enumerate(inv)}
    meta = list(inv.values())
    years = {r['source']:int(r['source'][:4]) for r in meta}
    menus = defaultdict(list)
    for i,r in enumerate(meta):
        menus[r['group_id']].append(i)
    first = {r['cluster']:min(years[s['source']] for s in meta if s['cluster']==r['cluster'])
             for r in meta}
    orders, planned = defaultdict(list),set()
    for r in table(BASE/'orders.csv'):
        year,pol,cost = int(r['end']),r['policy'],int(r['cost'])
        current = orders[year,pol,cost]
        assert int(r['slot'])==len(current)+1
        assert inv[r['left']]['source']==r['source']
        current.append((index[r['left']],index[r['right']]))
        planned.add(pol)
    rng = np.random.default_rng(20261214125)
    out = {n:{} for n in ('panels','teams','budgets','estimates')}
    split = {int(r['end']):r for r in table(BASE/'eligibility.csv')}
    assert sorted(split)==sorted(set(years.values()))[:-1]
    feasible = []
    for end in sorted(split):
        candidates, q = [], {}
        for group,ix in menus.items():
            r = meta[ix[0]]
            if years[r['source']]<=end and len(ix)==2:
                candidates.append(tuple(ix))
            if first[r['cluster']]>end:
                q[group] = ix
        count = lambda k:len({meta[i][k] for i,j in candidates})
        teams = {meta[ix[0]]['cluster'] for ix in q.values()}
        future = {meta[ix[0]]['source'] for ix in q.values()}
        omitted = {s for s in years if years[s]>end}-future
        ok = bool(q and count('backbone')>=8)
        derived = dict(binary=len(candidates),backbones=count('backbone'),flat=count('flat'),
                       future_menus=len(q),future_teams=len(teams),feasible=ok,
                       future_sources='|'.join(sorted(future)),excluded_later='|'.join(sorted(omitted)))
        assert all(str(v)==split[end][k] for k,v in derived.items())
        if not ok:
            continue
        feasible.append(end)
        # At feasible dates each future team has exactly one source, all queries are binary.
        assert len(teams)==len(future) and all(len(ix)==2 for ix in q.values())
        order_ids = []
        for _ in range(512):
            distinct = {}
            for a in rng.permutation(len(candidates)):
                i,j = candidates[a]
                distinct.setdefault(meta[i]['backbone'],(i,j))
                if len(distinct)==8:
                    break
            order_ids.append(list(distinct.values()))
        for cost in COSTS:
            n = cost//2
            methods = sorted(planned)
            paths = [orders[end,p,cost] for p in methods]
            for path in paths:
                assert set(path)<=set(candidates)
                assert len({meta[i]['backbone'] for i,j in path})==len(path)==n
            paths.extend([p[:n] for p in order_ids])
            # Matrix of paired differences. Solve the two response fields in one call.
            A = np.zeros((len(paths),n,len(meta)))
            for row,path in zip(A,paths):
                for j,(l,r) in enumerate(path):
                    row[j,l],row[j,r] = 1.,-1.
            beta = np.linalg.solve((A@K)@A.transpose(0,2,1)+.25*np.eye(n),A@Y.T)
            pred = (K@A.transpose(0,2,1))@beta
            for g,ix in q.items():
                r = meta[ix[0]]
                for k,field in enumerate(('archive','precision')):
                    true = Y[k,ix[0]]-Y[k,ix[1]]
                    assert abs(true)>1e-7
                    d = np.sign(true)*(pred[:,ix[0],k]-pred[:,ix[1],k])
                    hits = np.select([d>1e-7,d< -1e-7],[1.,0.],default=.5)
                    for p,hit in zip(methods+['random','uniform'],
                                     [*hits[:len(methods)],hits[len(methods):].mean(),.5],strict=True):
                        out['panels'][end,field,p,cost,r['cluster'],r['source'],r['backbone'],g] = [
                            abs(true)*(1-hit),hit]
        # Each team receives a unit of weight, divided equally among its backbones and menus.
        for field in ('archive','precision'):
            for p in planned | {'random','uniform'}:
                prefix = (end,field,p)
                curves = []
                for team in sorted(teams):
                    per_bb = defaultdict(list)
                    for g,ix in q.items():
                        r = meta[ix[0]]
                        if r['cluster']==team:
                            keys = [(c,team,r['source'],r['backbone'],g) for c in COSTS]
                            per_bb[r['backbone']].append([out['panels'][prefix+t] for t in keys])
                    curve = np.mean([np.mean(x,axis=0) for x in per_bb.values()],axis=0)
                    out['teams'][prefix+(team,)] = curve.mean(axis=0)
                    curves.append(curve)
                mean = np.mean(curves,axis=0)
                for j,c in enumerate(COSTS):
                    out['budgets'][prefix+(c,)] = mean[j]
                out['estimates'][prefix] = mean.mean(axis=0)
    report = {}
    for name,expected in out.items():
        seen,errors = set(),[]
        for r in table(BASE/(name+'.csv')):
            key = tuple(int(v) if k in ('cost','end') else v for k,v in r.items() if k not in ('regret','hit'))
            assert key not in seen
            seen.add(key)
            errors.append(float(np.max(np.abs(np.array(expected[key])-[float(r['regret']),float(r['hit'])]))))
        assert seen==expected.keys() and max(errors)<1e-11, (name, max(errors))
        report[name] = dict(rows=len(seen),max_absolute_error=max(errors))
    return dict(verified=report,eligibility_rows=len(split),
                order_ids=sum(map(len,orders.values())), feasible_ends=feasible,
                archive_regret={p:[float(out['estimates'][end,'archive',p][0]) for end in feasible]
                                for p in ['leading','greedy','exchange','uniform','random']})


if __name__=='__main__':
    cli = ArgumentParser(description=__doc__)
    cli.add_argument('--out',type=Path,required=True)
    target = cli.parse_args().out
    with rdBase.BlockLogs(),threadpool_limits(1):
        summary = run()
    target.parent.mkdir(parents=True,exist_ok=True)
    target.write_text(json.dumps(summary,sort_keys=True,indent=2)+'\n')
    print(target.read_text())
