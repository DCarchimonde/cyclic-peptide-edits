"""Cross-check B125/B126 or the reviewed B127 from source tables and frozen IDs. No production scoring imports."""
import argparse
import csv
import hashlib
import json
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
from xml.etree import ElementTree
import numpy as np
from scipy.sparse import csr_matrix
from rdkit import Chem, rdBase
from rdkit.Chem.rdFingerprintGenerator import GetMorganGenerator
from threadpoolctl import threadpool_limits
from pair_chemistry import ROOT, canonical, identity, edits_for
from thorpe_panels import build as thorpe_structures

DIR = ROOT/'results/multicentre'
LOCK = DIR/'lock'
TOL = 1e-7
TRIALS = 512


def table(file):
    with open(file, encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t' if file.suffix == '.tsv' else ','))


def checksum(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def reconstruct(inventory, donor_ids):
    """Recover option graphs and signed responses by original record and compound ID."""
    raw = {}
    with (ROOT/'data/raw/litefold_pampa.jsonl').open() as lines:
        for line in lines:
            r = json.loads(line)['row']
            raw[r['Source'], str(r['ID'])] = r
    ly = {r['Compound #']:r for r in table(ROOT/'data/raw/ly2024_smiles.csv')}
    wang = {r['source_compound']:r for r in table(ROOT/'configs/wang2015_pampa.csv')}
    lex = {r['Original_ID']:(i,r) for i,r in enumerate(table(ROOT/'cache/b60/PAMPA.csv'),1)
           if '2023.184196' in r['Link']}
    graphs, _ = thorpe_structures()
    for r in table(ROOT/'cache/swePAMPA.csv'):
        if r['ID'] in ('MC-4666','MC-4667','MC-4668'):
            graphs[r['Original_ID']] = r['SMILES']
    doc = ElementTree.parse(ROOT/'cache/PMC11348715.1.xml')
    tab, = [t for t in doc.iter('table-wrap') if 'PAMPA' in ''.join(t.find('caption').itertext())]
    rows = [[''.join(c.itertext()).strip() for c in row] for row in tab.iter('tr')]
    col = [''.join(c.split()) for c in rows[0]].index('logPapp')
    thorpe = {r[0].split()[0]:float(r[col].split()[0].replace('−','-'))
              for r in rows[1:] if '±' in r[col]}
    endpoints, structures = {}, {}
    for key,r in inventory.items():
        source, name, i = r['source'], r['name'], r['variant']
        if source == '2024_Thorpe':
            smiles, y = graphs[name], thorpe[name]
        elif source == '2023_LExact':
            j, a = lex[name]
            assert j == int(i) and a['Endpoint'].strip() == 'Minus_Log Peff'
            smiles, y = a['SMILES'], -float(a['Value'].split()[0])
            assert y == float(a['Standardized_Value'])
        else:
            a = raw[source,i]
            assert name == a['Original_Name_in_Source_Literature']
            smiles, y = a['SMILES'], float(a['PAMPA'])
            if source == '2015_Wang':
                assert wang[name]['record_id'].endswith(':'+i) and wang[name]['observation']=='quantified'
                y = float(wang[name]['pampa_log10_cm_s'])
            elif source == '2024_Ly':
                smiles, y = ly[name]['SMILES'], -float(ly[name]['PAMPA -LogPe'].split()[0])
        v = canonical(Chem.MolFromSmiles(smiles))
        edits, backbone = edits_for(v)
        p, = [p for p in edits if identity(source+p,'m') == r['group_id']]
        assert identity(source+p+v,'o') == key and identity(backbone,'b') == r['backbone']
        assert int(r['parent_n_idx']) == edits[p][0] and -10 < y < -4
        endpoints[key], structures[key] = y, (p,v,edits[p][0])
    for r in table(ROOT/'results/pairs/edits.csv'):
        key = r['pair_id']
        if key not in donor_ids:
            continue
        a = raw[r['source'],r['variant_record_ids'].split(':')[1]]
        v = canonical(Chem.MolFromSmiles(a['SMILES']))
        assert v == r['variant_smiles'] and float(a['PAMPA']) == float(r['variant_y'])
        endpoints[key] = float(a['PAMPA'])
        structures[key] = (r['parent_smiles'],v,int(r['parent_n_idx']))
    assert structures.keys() == inventory.keys() | donor_ids
    return structures, endpoints


def gram(structures):
    """Compute normalized inner products directly from sparse RDKit counts."""
    generators = [GetMorganGenerator(radius=n,includeChirality=True,includeRedundantEnvironments=n==6)
                  for n in (2,3,6)]
    def fp(i, x, **kw):
        return Counter(generators[i].GetSparseCountFingerprint(x,**kw).GetNonzeroElements())
    def cosine(rows):
        index, data, cols, ptr = {}, [], [], [0]
        for counts in rows:
            norm = sum(c*c for c in counts.values())**0.5
            for k,c in counts.items():
                if c:
                    cols.append(index.setdefault(k,len(index)))
                    data.append(c/norm)
            ptr.append(len(cols))
        x = csr_matrix((data,cols,ptr))
        return (x@x.T).toarray()
    vectors = []
    for parent,variant,site in structures:
        p,v = map(Chem.MolFromSmiles,(parent,variant))
        d = fp(1,v)
        d.subtract(fp(1,p))
        vectors.append((d,fp(2,p,fromAtoms=[site]),fp(0,p)))
    changes, sites, parents = map(cosine,zip(*vectors))
    return (changes+sites)*(1+parents)/4


def run(reviewed, excluded):
    report = DIR/('reviewed' if reviewed else 'readout')
    design = report if reviewed else LOCK
    if not __debug__:
        raise RuntimeError('Checks require Python assertions enabled')
    assert checksum(LOCK/'lock.json')=='9d8129fbc534ed284bf68debc118fe37b8573f5f46419f42e719b7e830735d3d'
    for name,digest in json.loads((LOCK/'lock.json').read_text()).items():
        path = next(d/name for d in (LOCK,DIR,ROOT/'scripts') if (d/name).is_file())
        assert checksum(path)==digest
    if reviewed:
        for name,digest in json.loads((report/'manifest.json').read_text()).items():
            path = next(d/name for d in (report,LOCK,ROOT/'scripts') if (d/name).is_file())
            assert checksum(path)==digest
    else:
        assert checksum(DIR/'exact/sets.csv')=='e1122bf66dbfdd1b125aa6cb371e41c1a97b3e2048edb1303430a3af96fa026e'
    inv = {r['pair_id']:r for r in table(LOCK/'inventory.csv')
           if r['role']=='eligible' and r['source'] not in excluded}
    authors = {r['source']:r['author_cluster'] for r in table(DIR/'author_clusters.tsv')}
    menus, info = defaultdict(list), {}
    for k,r in inv.items():
        a = authors[r['source']]
        assert a != 'UCSC' and all((a==authors[t['source']])==(r['cluster']==t['cluster']) for t in inv.values())
        g = r['group_id']
        menus[g].append(k)
        info[g] = (r['cluster'],r['source'],r['backbone'],bool(r['parent']))
    pools, orders = table(LOCK/'pools.csv'), table(design/'orders.csv')
    donors = {r[c] for r in pools if r['arm']!='external' for c in ['left','right']}
    structures, y = reconstruct(inv, donors)
    index = {k:i for i,k in enumerate(structures)}
    Y, K = np.array([y[k] for k in index]), gram(structures.values())
    assert len(set(x[1] for x in info.values()))==11-len(excluded)
    teams = sorted({v[0] for v in info.values()})
    results, perturbations = {}, {}
    if reviewed:
        # Each pair and each menu is internal to one team. An additive shift cancels.
        sign = np.array(list(product((1,-1),repeat=len(teams))))
        by_option = np.array([teams.index(inv[k]['cluster']) for k in inv])
        flipped = sign[:,by_option]*Y[:len(inv)]
    def evaluate(held,arm,policy,paths):
        # Every path has the same budget. Use both explicitly named columns.
        pairs = np.array([[(index[l],index[r]) for l,r in p] for p in paths])
        l, r = pairs.transpose(2,0,1)
        a,b,c,d = l[:,:,None], r[:,:,None], l[:,None,:], r[:,None,:]
        system = K[a,c]+K[b,d]-K[a,d]-K[b,c]+0.25*np.eye(l.shape[1])
        beta = np.linalg.solve(system,(Y[l]-Y[r])[...,None])
        for g,ids in menus.items():
            if held not in ('all',info[g][0]):
                continue
            q = np.array([index[i] for i in ids])
            z = ((K[q[:,None],c]-K[q[:,None],d])@beta).squeeze(-1)
            if reviewed and arm=='external' and policy in ('greedy','exchange','leading'):
                beta_all = np.linalg.solve(system[0],(flipped[:,l[0]]-flipped[:,r[0]]).T)
                pred = (K[np.ix_(q,l[0])]-K[np.ix_(q,r[0])])@beta_all
                best = pred >= pred.max(axis=0)-TOL
                gap_all = flipped[:,q].max(axis=1)-flipped[:,q].T
                perturbations[policy,g,l.shape[1]*2] = (gap_all*best).sum(axis=0)/best.sum(axis=0)
            wins = z >= z.max(axis=1,keepdims=True)-TOL
            gap = max(Y[q])-Y[q]
            loss = np.column_stack([gap,gap<=TOL])
            score = ((wins@loss)/wins.sum(axis=1,keepdims=True)).mean(axis=0)
            cost = 2*l.shape[1]
            assert (arm,policy,cost,g) not in results
            results[arm,policy,cost,g] = score
            if arm!='flat':
                results.setdefault((arm,'uniform',cost,g), loss.mean(axis=0))
    rng = np.random.default_rng(20261214125)
    coincident = 0
    for job in table(design/'instances.csv'):
        arm, held = job['arm'],job['held']
        n_pairs = int(job.get('pairs',8))
        is_external = held!='all'
        pool_arm = 'external' if is_external else arm
        pool = [r for r in pools if r['arm']==pool_arm and r['held']==held and
                (not is_external or (r['left'] in inv and r['right'] in inv))]
        fixed, separate = defaultdict(list), defaultdict(list)
        for r in orders:
            if (r['arm'],r['held'])!=(arm,held):
                continue
            assert r['source'] not in excluded
            l,u = r['left'],r['right']
            if r['policy']=='D_fixed':
                separate[int(r['cost'])//2].append((l,u))
            else:
                fixed[r['policy']].append((l,u))
                assert len(fixed[r['policy']])*2==int(r['cost'])
        if arm=='external':
            coincident += fixed['greedy']==fixed['exchange']
        if reviewed:
            assert len(pool)==int(job['pool'])
            assert sum(not is_external or h==held for h,*_ in info.values())==int(job['menus'])
        if is_external:
            field = 'flat' if arm=='flat7' else 'backbone'
            assert {frozenset((r['left'],r['right'])) for r in pool} == {
                frozenset(v) for g,v in menus.items() if len(v)==2 and info[g][0]!=held}
            if reviewed:
                assert len({inv[r['left']][field] for r in pool})==int(job['backbones'])
            for row in pool:
                u,v = (inv[row[c]] for c in ('left','right'))
                assert u['group_id']==v['group_id'] and u['cluster']!=held
                assert u['backbone']==v['backbone']==row['backbone']
                assert all(t['flat']!=u['flat'] for t in inv.values() if t['cluster']==held)
            for path in [*fixed.values(),*separate.values()]:
                assert len({inv[l][field] for l,r in path})==len(path)
        for path in [*fixed.values(),*separate.values()]:
            assert set(path)<={(r['left'],r['right']) for r in pool}
        assert all(len(p)==n_pairs for p in fixed.values())
        paths = []
        for _ in range(0 if arm in ('chiral7','flat7') else TRIALS):
            first = {}
            for j in rng.permutation(len(pool)):
                t = pool[j]
                first.setdefault(t['backbone'],(t['left'],t['right']))
                if len(first)==n_pairs:
                    break
            paths.append(list(first.values()))
        for n in range(1,n_pairs+1):
            if paths:
                evaluate(held,arm,'random',[p[:n] for p in paths])
            if separate:
                assert len(separate[n])==n
                evaluate(held,arm,'D_fixed',[separate[n]])
            for policy,p in fixed.items():
                evaluate(held,arm,policy,[p[:n]])
    if not reviewed:
        extra = defaultdict(list)
        for r in table(DIR/'exact/sets.csv'):
            extra[r['held'],r['restrict'],r['policy'],int(r['cost'])].append((r['left'],r['right']))
        for (held,mode,policy,cost),p in extra.items():
            assert len(p)*2==cost and len({inv[j][mode] for j,_ in p})==len(p)
            evaluate(held,'external' if mode=='backbone' else 'flat',policy,[p])
    summary = check(results,info,report,perturbations)
    if reviewed:
        summary.update(excluded=sorted(excluded),manifest_sha256=checksum(report/'manifest.json'))
    return dict(summary, external_options=len(inv), donor_options=len(donors),
                external_source_compounds=len({(r['source'],r['variant']) for r in inv.values()}),
                matching_greedy_exchange_paths=coincident)


def check(results,info,report,perturbations):
    # Absolute weights per menu from counts. Derive all estimates before opening the score tables.
    teams = sorted({v[0] for v in info.values()})
    def weights(keep):
        members = [g for g in info if keep(g)]
        counts = [Counter(info[g][:j] for g in members) for j in range(1,4)]
        w = np.zeros(len(info))
        for i,g in enumerate(info):
            if g in members:
                t,s,b,_ = info[g]
                papers = sum(team==t for team,_ in counts[1])
                backbones = sum((team,source)==(t,s) for team,source,_ in counts[2])
                w[i] = 1/(len(counts[0])*papers*backbones*counts[2][t,s,b])
        assert abs(w.sum()-1)<1e-12
        return w
    wt = {team:weights(lambda g:info[g][0]==team) for team in teams}
    pop = {'primary':weights(lambda g:True), 'observed_parent':weights(lambda g:info[g][3]),
           'equal_menu':np.ones(len(info))/len(info)}
    for t in teams:
        pop['without_'+t] = weights(lambda g:info[g][0]!=t)
    estimates,clusters,budgets = {},{},{}
    for a,p in sorted({key[:2] for key in results}):
        costs = list(range(2,15 if a in ('chiral7','flat7') else 17,2))
        raw = np.array([[results[a,p,c,g] for c in costs] for g in info])
        for tag,w in pop.items():
            estimates[a,p,tag] = w @ raw.mean(axis=1)
        for team,w in wt.items():
            clusters[a,p,team] = w @ raw.mean(axis=1)
        for j,c in enumerate(costs):
            budgets[a,p,c] = pop['primary'] @ raw[:,j,:]
    errors = {}
    for name,expected in [('panels',results),('clusters',clusters),('budgets',budgets),('estimates',estimates)]:
        seen, diffs = set(), []
        for r in table(report/(name+'.csv')):
            key = r['arm'],r['policy']
            if 'cost' in r:
                key += (int(r['cost']),)
            if name=='panels':
                g = r['group_id']
                assert info[g]==(r['cluster'],r['source'],r['backbone'],r['observed_parent']=='True')
                key += (g,)
            elif name!='budgets':
                key += (r.get('population',r.get('cluster')),)
            assert key not in seen
            seen.add(key)
            diffs.append(max(abs(expected[key]-[float(r['regret']),float(r['hit'])])))
        assert seen==expected.keys() and max(diffs)<1e-11, (name,max(diffs))
        errors[name] = dict(rows=len(diffs),max_absolute_error=max(diffs))
    if perturbations:
        signs = [''.join(s) for s in product('+-',repeat=len(teams))]
        reflections = {r['signs']:r for r in table(report/'reflections.csv')}
        assert set(signs)==set(reflections)
        diffs = []
        for pol in ('leading','greedy','exchange'):
            paths = np.array([[perturbations[pol,g,c] for c in range(2,17,2)] for g in info])
            flip_scores = pop['primary'] @ paths.mean(axis=1)
            expected = [float(reflections[k][pol]) for k in signs]
            diffs.append(float(max(abs(flip_scores-expected))))
        assert max(diffs)<1e-11
        errors['reflections'] = dict(rows=len(signs),max_absolute_error=max(diffs))
    primary = {p:dict(zip(('regret','hit'),v.tolist())) for (a,p,tag),v in estimates.items()
               if a=='external' and tag=='primary'}
    gaps = {t:float(clusters['external','leading',t][0]-clusters['external','greedy',t][0]) for t in teams}
    return dict(sources=len({x[1] for x in info.values()}),clusters=len(teams),menus=len(info),
                primary=primary, comparison=errors, leading_minus_greedy_by_cluster=gaps)


if __name__=='__main__':
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument('--out',type=Path,required=True)
    args.add_argument('--reviewed',action='store_true',help='Audit the B127 orders and readout after removing Kaneda')
    args.add_argument('--exclude',action='append',default=[],help='Additional source removed in a later reviewed rerun')
    options = args.parse_args()
    out = options.out
    if options.exclude and not options.reviewed:
        args.error('--exclude requires --reviewed')
    excluded = {'2018_Kaneda',*options.exclude} if options.reviewed else set()
    with rdBase.BlockLogs(), threadpool_limits(1):
        summary = run(options.reviewed,excluded)
    out.parent.mkdir(exist_ok=True,parents=True)
    out.write_text(json.dumps(summary,indent=2,sort_keys=True)+'\n')
    print(out.read_text())
