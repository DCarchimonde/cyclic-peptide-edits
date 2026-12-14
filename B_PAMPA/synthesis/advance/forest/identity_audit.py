"""Check saved menus against identities and reattach positional edits.

Run with python -B synthesis/advance/forest/identity_audit.py --cache runs/adv
from B_PAMPA. Only singleton outcomes enter the positional predictor check.
"""
from pathlib import Path
import argparse
from collections import Counter, defaultdict
import csv
import json
import os
import sys

for env in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[env] = '1'
ROOT = Path(__file__).resolve().parent
CAL = ROOT.parent / 'calibration'
sys.path.insert(0, str(CAL))
from fit import load_src, more
from sources import P, check, family, names, raw
import numpy as np
from rdkit import Chem
from sklearn.ensemble import ExtraTreesRegressor


def reattach(parent, symbol):
    """All achiral products of adding one substituent at an aromatic CH."""
    mol = Chem.MolFromSmiles(parent)
    out = set()
    for atom in mol.GetAtoms():
        if (not atom.GetIsAromatic() or atom.GetAtomicNum() != 6
                or atom.GetFormalCharge() or not atom.GetTotalNumHs()):
            continue
        editable = Chem.RWMol(mol)
        j = editable.AddAtom(Chem.Atom(symbol))
        editable.AddBond(atom.GetIdx(), j, Chem.BondType.SINGLE)
        product = editable.GetMol()
        Chem.SanitizeMol(product)
        out.add(Chem.MolToSmiles(product, False))
    return out


def position_check(rows, keys, training, all_groups, menus, panels):
    """Reconstruct parent assignment without responses and verify forecast ties."""
    index = defaultdict(set)
    for group in all_groups.values():
        if len(group) < 3:
            continue
        for i in group:
            for candidate in family(keys[i]):
                index[candidate].add(i)
    candidates = sorted(
        (a for a, g in index.items() if 3 <= len(g) <= 24),
        key=lambda a: (-len(index[a]), P.digest('|'.join(a))))
    seen, selected = set(), []
    for a in candidates:
        group = index[a]
        if seen.isdisjoint(group):
            selected.append(a)
            seen.update(group)
    assert len(selected) == len(menus)
    counts = Counter()
    ambiguous, reversible = [], 0
    for j, (ids, chosen) in enumerate(zip(menus, selected)):
        assert ids == sorted(index[chosen], key=lambda i: P.digest(keys[i]))
        origins = set.intersection(*(set(family(keys[i])) for i in ids))
        assert chosen in origins
        counts[len(origins)] += 1
        if len(origins) > 1:
            ambiguous.append(j)
        for parent, symbol in origins:
            assert {keys[i] for i in ids} <= reattach(parent, symbol)
        reversible += len(ids)
    # Preserve the original order of unique training formulas.
    def features(indices):
        return np.array([P.descriptors(Chem.MolFromSmiles(keys[i])) for i in indices])
    reg = ExtraTreesRegressor(n_estimators=128, min_samples_leaf=2, random_state=741, n_jobs=1)
    reg.fit(features(training), np.array([rows[i][1] for i in training]))
    features_test = features([i for ids in menus for i in ids])
    pred = reg.predict(features_test)
    boundaries = np.cumsum([len(x) for x in menus])[:-1]
    blocks = np.split(pred, boundaries)
    descriptor_blocks = np.split(features_test.astype('float32'), boundaries)
    tied = sum(int(np.ptp(block) == 0) for block in blocks)
    assert tied == len(menus)
    return dict(
        eligible=len(candidates), menus=len(menus),
        parents_under_recorded_assignment=len({a for a, _ in selected}),
        origins_per_menu={str(n): v for n, v in sorted(counts.items())},
        ambiguous_menu_zero_based=ambiguous,
        products_regenerated=reversible, menus_regenerated=len(menus),
        assignment_by_substituent=dict(Counter(a[1] for a in selected)),
        identical_float32_descriptor_menus=sum(int(np.all(x == x[0])) for x in descriptor_blocks),
        exactly_tied_prediction_menus=tied,
        largest_prediction_spread=float(max(np.ptp(x) for x in blocks)),
        first_two_by_hash_equal_pair=sum(g['pair'] == [0, 1] for g in panels))


def audit(cache):
    check(cache)
    P.RDLogger.DisableLog('rdApp.*')
    base = json.loads((ROOT / 'frozen/manifest.json').read_text())
    calibration = json.loads((CAL / 'frozen/index.json').read_text())
    for path in ([ROOT / i for i in ['PROTOCOL.md', 'forest.py', 'lock.py', 'sources.py']]
                 + [ROOT.parents[1] / 'transfer' / i for i in ['plan.py', 'pooled.py']]):
        assert base['hashes'][path.name] == P.checksum(path)
    assert calibration['code'] == P.checksum(CAL / 'fit.py')
    assert calibration['protocol'] == P.checksum(CAL / 'PROTOCOL.md')
    summary = dict(tasks={}, normalized_cas_counts={})
    for fn in ['Misc/webbook_constants.tsv', 'Misc/Physical Constants of Organic Compounds.csv',
               'Misc/CRC Handbook Organic RI.csv', 'Environment/Syrres logP data.csv.gz',
               *sorted({v[0] for v in more.values()})]:
        ids = [r['CAS'].replace('-', '') for r in csv.DictReader(raw(cache, fn), delimiter='\t')]
        assert all(ids) and len(set(ids)) == len(ids)
        summary['normalized_cas_counts'][fn] = len(ids)
    for src in names + list(more):
        info = calibration['tasks'][src]
        plan = CAL / 'frozen' / (src + '.json')
        assert P.checksum(plan) == info['plan']
        menus = [q['idx'] for q in json.loads(plan.read_text())]
        if src in names:
            file = ROOT / 'frozen' / (src + '.json')
            assert P.checksum(file) == base['tasks'][src]['hash']
            panels = json.loads(file.read_text())
            assert menus == [q['indices'] for q in panels]
        rows = load_src(src, cache)
        keys, formulas, by_key = {}, {}, defaultdict(list)
        for i, (s, _, _) in enumerate(rows):
            data = P.identity('generic', {'smiles': s})
            if isinstance(data, str):
                continue
            keys[i], formulas[i] = data[0], data[2]
            by_key[keys[i]].append(i)
        by_formula = defaultdict(list)
        for v in by_key.values():
            if len(v) == 1:
                by_formula[formulas[v[0]]].append(v[0])
        train = [v[0] for v in by_formula.values() if len(v) == 1]
        pairs = [v for v in by_formula.values() if len(v) == 2]
        test = [i for g in menus for i in g]
        assert len({keys[i] for i in test}) == len(test) == info['products']
        assert all(len(by_key[keys[i]]) == 1 for i in test)
        assert (len(train), len(pairs), len(menus)) == (info['training'], info['pairs'], info['menus'])
        assert all(3 <= len(g) <= 24 and len({formulas[i] for i in g}) == 1 for g in menus)
        t = {formulas[i] for i in train}
        u = {formulas[g[0]] for g in pairs}
        v = {formulas[g[0]] for g in menus}
        assert t.isdisjoint(u) and t.isdisjoint(v) and u.isdisjoint(v)
        if src == 'site':
            pos = position_check(rows, keys, train, by_formula, menus, panels)
            assert pos['parents_under_recorded_assignment'] == info['unique_parents']
            assert pos['assignment_by_substituent'] == info['edits']
            assert pos['eligible'] == info['eligible']
            summary['site'] = pos
        else:
            paired = src in ('tb', 'tm')
            eligible = [{i for i in g if not paired or rows[i][2] is not None}
                        for _, g in sorted(by_formula.items())]
            assert [set(g) for g in menus] == [g for g in eligible if 3 <= len(g) <= 24]
        summary['tasks'][src] = dict(train_formulas=len(t), calibration_formulas=len(u),
                                     test_formulas=len(v), menus=len(menus), test_keys=len(test),
                                     shared_between_splits=len(t & u | t & v | u & v))
        print(src, summary['tasks'][src], flush=True)
    return summary


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--cache', type=Path, required=True)
    parser.add_argument('--out', type=Path, default=ROOT / 'identity.json')
    args = parser.parse_args()
    result = audit(args.cache)
    P.save(args.out, result)
    print(result['site'])
