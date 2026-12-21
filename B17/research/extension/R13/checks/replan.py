"""Post hoc leave-one-source-document-out reallocation on ExternalPapp.

From the archive root run python -B checks/replan.py. The default output is
bench/summary/replan.csv. Rerunning with --output PATH writes only that file.
The list is optimized on the surviving roster, not on the omitted document.
All prefixes, including a skip, retain their original forecast draws and prices.
The fixed-list sensitivity drops the same rows without returning to budget.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from threadpoolctl import threadpool_limits

ROOT = Path.cwd()
sys.path.insert(0, str(ROOT / "src"))
import planner
import independent13
import design

if not __debug__:
    raise RuntimeError("Run without -O so that all comparisons are checked.")


def load_locked(path):
    hashes = {row.split('  ', 1)[1]: row[:64] for row in
              (ROOT / 'BEFORE_EVALUATION.sha256').read_text().splitlines()}
    raw = (ROOT / path).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == hashes[path]
    return json.loads(raw)


def allocate(doc, plan):
    blocks = np.asarray(doc['blocks'])
    labels = sorted(set(blocks.tolist()))
    assert len(labels) == 39 and len(blocks) == 68
    tab = plan['actions']
    scale = doc['sigma']
    assert plan['scale'] == scale
    assert plan['groups'] == [item['ids'] for item in doc['targets']]
    assert len(tab) == len(blocks) == len(doc['targets'])
    # Generate once, before omitting any source. Keep original group indices.
    paths = []
    for i, (item, actions) in enumerate(zip(doc['targets'], tab)):
        draws = design.sample(item, i, scale)
        assert draws.shape == (8192, len(item['ids']))
        assert [a['reads'] for a in actions] == [0] + list(range(2, draws.shape[1] + 1))
        paths.append({a['reads']: draws[:, :(a['reads'] or 1)].min(axis=1)
                      for a in actions})
        for a in actions:
            nominal = np.mean(paths[i][2] - paths[i][a['reads']])
            assert abs(nominal - a['nominal']) < 2e-12
            assert abs(nominal * a['stress_price'] - a['stress']) < 2e-12

    full = [len(s) for s in plan['plans']['new'][0]['sets']]
    assert plan['plans']['new'] == [dict(weight=1., sets=[list(range(k)) for k in full])]
    schedules = []
    for omitted in [None] + labels:
        keep = [i for i, name in enumerate(blocks) if omitted != name]
        g = len(keep)
        rows = [tab[i] for i in keep]
        # The oracle also checks the optimum using an independent DP.
        opt = planner.oracle(rows, 'stress')
        chosen = [row[j] for row, j in zip(rows, opt)]
        counts = [a['reads'] for a in chosen]
        assert sum(counts) == 2*g
        ref = np.stack([paths[i][2] for i in keep])
        prop = np.stack([paths[i][n] for i, n in zip(keep, counts)])
        weights = np.asarray([a['stress_price'] for a in chosen])
        guard = planner.weighted_min(ref, prop, weights)
        assert abs(guard-independent13.gain(ref, prop, weights)) < 1e-8
        if guard <= 1e-9:
            counts = [2]*g
        assert sum(counts) == 2*g
        if omitted is None:
            assert counts == full
            assert abs(guard-plan['gate']['stress']['minimum']) < 1e-10
        schedules.append((omitted, keep, counts, [full[i] for i in keep], guard))
    return schedules


def assess(doc, schedules):
    # First access to endpoint observations. All 40 lists already determined.
    from evaluate import observed
    scale = doc['sigma']
    outcomes = observed(doc)
    base = np.array([np.max(v)-np.max(v[:2]) for v in outcomes])
    rows = []
    for omitted, keep, counts, fixed, guard in schedules:
        g = len(keep)
        rec = dict(omitted_document=omitted or 'NONE', groups=g, budget=2*g,
                   fixed_reads=sum(fixed), new_reads=sum(counts),
                   guard=guard, accepted=int(guard > 1e-9), skips=counts.count(0),
                   changed_groups=sum(a != b for a,b in zip(fixed, counts)),
                   # Each entry is original group:fixed prefix length>new length.
                   changes=' '.join(f'{i+1}:{a}>{b}' for i,a,b in zip(keep, fixed, counts) if a!=b))
        b = base[keep]
        for name, lengths in [('fixed', fixed), ('new', counts)]:
            t = np.array([np.max(outcomes[i])-np.max(outcomes[i][:(n or 1)])
                          for i,n in zip(keep, lengths)])
            # Positive least gain and hit change favor the new rule.
            # Negative regret difference favors the new rule.
            rec[name+'_regret'] = float(np.mean(t-b))
            rec[name+'_hits'] = int(np.count_nonzero(t == 0)-np.count_nonzero(b == 0))
            rec[name+'_hit_rate'] = rec[name+'_hits']/g
            rec[name+'_least'] = independent13.gain(b/scale, t/scale)
            assert abs(rec[name+'_least'] - planner.weighted_min(
                b[:,None]/scale, t[:,None]/scale, np.ones(g))) < 1e-10
        if omitted is None:
            with open(ROOT/'bench/summary/policies.csv', encoding='utf-8', newline='') as f:
                anchor = next(r for r in csv.DictReader(f)
                              if r['id']=='ExternalPapp' and r['policy']=='new')
            for k, v in [('regret','del_regret'), ('hit_rate','del_hit'), ('least','least')]:
                assert abs(rec['new_'+k]-float(anchor[v])) < 1e-12
        else:
            rows.append(rec)
    return rows


def run():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output', type=Path, default=ROOT/'bench/summary/replan.csv')
    dest = ap.parse_args().output
    doc = load_locked('bench/input/ExternalPapp.json')
    plan = load_locked('bench/plans/ExternalPapp.json')
    schedules = allocate(doc, plan)
    results = assess(doc, schedules)
    with dest.open('w', encoding='utf-8', newline='') as f:
        writer = csv.DictWriter(f, list(results[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(results)
    print('Document deletions',len(results),'accepted',sum(r['accepted'] for r in results),
          'schedule changes',sum(r['changed_groups']>0 for r in results),
          'fixed budget mismatches',sum(r['fixed_reads']!=r['budget'] for r in results))
    for field in list(results[0])[1:]:
        if field in ('accepted','changes'):
            continue
        l = [r[field] for r in results]
        print(field, min(l), max(l))
    for metric in ['regret', 'hit_rate', 'least']:
        ds = np.array([r['new_'+metric]-r['fixed_'+metric] for r in results])
        print(metric, 'replanned minus fixed', ds.min(), ds.max(),
              'decreases', sum(ds < -1e-12), 'increases', sum(ds > 1e-12))
    print('Output:', dest)


if __name__=='__main__':
    with threadpool_limits(limits=1):
        run()
