"""Independent reconstruction from B28 inputs, B55 purchases and aggregate benchmarks.

Run from B_PAMPA with --out runs/context_check. Pass --orders pointing at
choice_orders_local.json to reuse a B55 run. The default rebuilds B55 in a
temporary directory. Only the verification summary is written to --out.
"""
import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from rdkit import Chem
from threadpoolctl import threadpool_limits

import choice_orders
import heldout_design as study
import source_swap
import support_design as base

ROOT = base.ROOT
DOPT = ('d_opt_binary', 'd_opt_exchange')
METRICS = ['regret', 'hit', 'large_loss']
ORDERS = ('greedy', 'exchange', 'random')
POWERS = (1., 0., .25, .5, .75)
RANK_ARMS = ('original_greedy_raw', 'original_exchange_raw', 'undirected_exchange_raw',
             'undirected_exchange_sign', 'signed_rank', 'median_clip', 'pair_normalized')
PATTERNS = [s for k in range(9) for s in combinations(range(8), k)]
B55 = '64a7f79d60758fbc51a8a500cdc1582b8d3afb2dd648aa870452d91827f3e46f'


def get_orders(path, threads):
    if path is None:
        with TemporaryDirectory() as tmp:
            choice_orders.main(Path(tmp), threads)
            return get_orders(Path(tmp) / choice_orders.FROZEN, threads)
    raw = path.read_bytes().replace(b'\r\n', b'\n').replace(b'\n', b'\r\n')
    if sha256(raw).hexdigest() != B55:
        raise ValueError("Expected original B55 purchases")
    return json.loads(raw)


class Reference:
    def __init__(self):
        self.digests = {}
        self.counts = Counter()
        self.schedules = 0
        self.roundoff = {}
        self.max_gap = 0.

        def table(file, *index):
            self.digests[file] = sha256((ROOT/file).read_bytes().replace(b'\r\n', b'\n')).hexdigest()
            return pd.read_csv(ROOT/file).set_index(list(index), verify_integrity=True).sort_index()

        self.schedules_expected = json.loads((ROOT/'reference_context/schedules.json').read_bytes())
        self.factorial = table('value_factorial/means.csv', 'target', 'method', 'decoder', 'budget')
        self.omissions = table('reference_stability/omissions.csv',
                               'target', 'scenario', 'index', 'method', 'decoder')
        self.precision = table('contrast_precision/metrics.csv', 'target', 'order', 'kernel', 'power', 'budget')
        self.means = table('reference_context/means.csv', 'target', 'removed', 'policy')
        self.effects = table('reference_context/contrasts.csv', 'target', 'removed', 'control')
        self.curves = table('reference_context/curves.csv', 'target', 'removed', 'policy', 'cost')
        self.patterns = table('signed_rank/patterns.csv', 'target', 'removed')
        self.ranks = table('signed_rank/contrasts.csv', 'target', 'scenario', 'control')

    def check(self, label, observed, expected):
        a, b = np.asarray(observed, float), np.asarray(expected, float)
        if a.shape != b.shape:
            raise ValueError(f"Unexpected shape in {label}")
        gap = float(np.max(np.abs(a-b)))
        if not gap < 1e-10:
            raise ArithmeticError((label, gap, a, b))
        self.counts[label] += a.size
        self.max_gap = max(self.max_gap, gap)


def indicators(mol, site):
    """Walk from the NH toward the adjacent ring CH. Use no stereo channel."""
    path, = [p for p in mol.GetRingInfo().AtomRings() if len(p) > 8 and site in p]
    i = path.index(site)
    step = 1 if mol.GetAtomWithIdx(path[(i+1) % len(path)]).GetTotalNumHs() else -1
    ring = [mol.GetAtomWithIdx(path[(i+step*j) % len(path)]) for j in range(len(path))]
    state = ['O' if a.GetSymbol() == 'O' else 'H' if a.GetTotalNumHs() else 'P' if a.IsInRingSize(5) else 'M'
             for a in ring if a.GetSymbol() in ('N', 'O')]
    window = ''.join(state[j] for j in range(-3, 4))
    if window[3] != 'H':
        raise ValueError("Expected a central NH")

    def raw(s):
        return Counter((j, s[j:j+n]) for n in (1, 2) for j in range(8-n))
    return raw(window), raw(window) + raw(window[::-1])


def embeddings(x):
    data = [indicators(Chem.MolFromSmiles(a), n)
            for a, n in zip(x.parent_smiles, x.parent_n_idx, strict=True)]
    full = base.design_matrix(x)
    yield 'original', full
    for j, k in enumerate(('state_mix', 'undirected')):
        keys = sorted(set().union(*[s[j].keys() for s in data]))
        dx = np.array([[s[j][key] for key in keys] for s in data], float)
        dx /= np.linalg.norm(dx, axis=1, keepdims=True)
        yield k, (full+dx@dx.T)/2


def midranks(d):
    """Count smaller nonzero peers and half the ties directly."""
    a = np.round(abs(d), 12)
    bigger = (a[:, :, None] > a[:, None, :]) & (a[:, None, :] > 0)
    tied = a[:, :, None] == a[:, None, :]
    values = bigger.sum(axis=2) + (tied.sum(axis=2)+1)/2
    denom = np.maximum((a > 0).sum(axis=1, keepdims=True), 1)
    return np.where(a > 0, values*np.sign(d)/denom, 0.)


def bounded_labels(d):
    scale = np.median(np.round(abs(d), 12), axis=1, keepdims=True)
    clipped = np.sign(d)*np.minimum(np.where(scale > 0, scale, np.inf), abs(d))
    numer = d[:, :, None]
    denom = np.sqrt(numer**2 + d[:, None, :]**2)
    normalized = np.divide(numer, denom, out=np.zeros_like(denom), where=denom != 0).mean(axis=2)
    return np.stack([d, np.sign(d), midranks(d), clipped, normalized], axis=-1)


def solve_menu(g, a, query, y, sizes, mode):
    """Separate Cholesky solves at each prefix. Score equal-sized menus together."""
    frames = []
    cursor = np.cumsum(sizes)-sizes
    for k in range(1, 9):
        ids = a[:, :k]
        z = g[query[:, None, None], ids]-g[query[:, None, None], ids+1]
        v, w = ids[:, :, None], ids[:, None, :]
        mat = g[v, w]+g[v+1, w+1]-g[v, w+1]-g[v+1, w]+.25*np.eye(k)
        factor = np.linalg.cholesky(mat)
        d = y[ids]-y[ids+1]
        if mode == 'rank':
            responses = bounded_labels(d)
        else:
            powers = POWERS if mode in ('original', 'state_mix') else POWERS[:2]
            responses = np.sign(d[..., None])*np.abs(d[..., None])**np.array(powers)
        coefs = np.linalg.solve(factor.transpose(0, 2, 1), np.linalg.solve(factor, responses))
        if mode == 'original':
            diagonal = np.diagonal(mat, axis1=1, axis2=2)[:, :, None]
            coefs = np.concatenate([coefs, responses[:, :, :2]/diagonal], axis=2)
        predictions = np.einsum('qij,ijk->qik', z, coefs)
        loss = np.empty((len(sizes), len(ids), coefs.shape[2], 3))
        for s in set(sizes):
            mask = sizes == s
            rows = cursor[mask, None]+np.arange(s)
            pred = predictions[rows]
            true = y[query[rows]]
            selected = pred >= pred.max(axis=1, keepdims=True)-1e-7
            weight = selected/selected.sum(axis=1, keepdims=True)
            sub = true.max(axis=1, keepdims=True)-true
            reg = (weight*sub[..., None, None]).sum(axis=1)
            match = (weight*(sub <= 1e-7)[..., None, None]).sum(axis=1)
            loss[mask] = np.stack([reg, match, reg >= np.log10(2)], axis=-1)
        frames.append(loss)
    return np.stack(frames, axis=-2)


def purchases(pool, bb, gram, starts, *, alternate=False):
    """Greedy rank-one pivots, then score swaps by Cholesky residual variance."""
    x = starts[pool]
    c = gram[np.ix_(x, x)]-gram[np.ix_(x, x+1)]-gram[np.ix_(x+1, x)]+gram[np.ix_(x+1, x+1)]
    greedy, cf, ok = [], np.copy(c), np.ones(len(pool), bool)
    for _ in range(8):
        k = np.argmax(np.where(ok, cf.diagonal(), -np.inf))
        greedy.append(k)
        ok[bb[pool] == bb[pool[k]]] = False
        cf -= cf[:, k, None]*cf[:, k][None, :]/(cf[k, k]+.25)
    # B55 used left-associative subtraction in greedy selection but grouped
    # the two differences for exchange. Preserve this choice at tied maxima.
    if not alternate:
        c = ((gram[np.ix_(x, x)]-gram[np.ix_(x, x+1)]) -
             (gram[np.ix_(x+1, x)]-gram[np.ix_(x+1, x+1)]))
    result = np.array(greedy)
    for j in range(8):
        avail = np.flatnonzero(~np.isin(bb[pool], bb[pool[np.delete(result, j)]]))
        cumulative = np.zeros(len(avail))
        for end in range(j+1, 9):
            rest = np.delete(result[:end], j)
            v = c.diagonal()[avail]+.25
            if len(rest):
                suffix = c[np.ix_(rest, avail)]
                solved = np.linalg.solve(np.linalg.cholesky(c[np.ix_(rest, rest)]+.25*np.eye(end-1)), suffix)
                v -= np.sum(solved**2, axis=0)
            cumulative += np.log(v)
        if cumulative.max() > cumulative[np.where(avail == result[j])[0][0]] + 1e-10:
            result[j] = avail[np.argmax(cumulative)]
    return np.stack((pool[greedy], pool[result]))


def schedules(idx, tag, pool, removed, bb, gram, starts):
    clean = pool[~removed[pool]]
    chosen = dict(zip(DOPT, purchases(clean, bb, gram, starts), strict=True))
    for s in range(32):
        rng = np.random.default_rng([2026121346, 0, idx, tag['rep'], tag['block'], s])
        records = {}
        for candidate in rng.permutation(pool):
            if not removed[candidate]:
                records.setdefault(bb[candidate], candidate)
            if len(records) == 8:
                break
        chosen[f'random_{s:02}'] = np.array(list(records.values()))
    return chosen


def weights(menus, idx):
    result = []
    for j, key in enumerate(('protocol', 'backbone')):
        labels = menus[key+'_id'].to_numpy()
        mat = (np.unique(labels)[:, None] == labels[None, :]).astype(float)
        n = len(mat)
        w = np.random.default_rng([2026121357, idx, j]).multinomial(n, np.ones(n)/n, size=5000)
        result.append((key, mat, w))
    return result


def compare(ref, grouping, diff, row, label):
    ref.check(label+'_delta', diff.mean(axis=0), row[METRICS])
    for key, mat, w in grouping:
        total = mat @ diff[:, 0]
        count = mat.sum(axis=1)
        low, high = np.quantile((w @ total)/(w @ count), [.025, .975])
        fields = ['_lo', '_hi', '_equal']
        values = [low, high, (total/count).mean()]
        if label == 'B103':
            fields.append('_omit_max')
            values.append(((diff[:, 0].sum()-total)/(len(diff)-count)).max())
        ref.check(label+'_intervals', values, row[[key+k for k in fields]])


def check_context(ref, name, removed, results, grouping):
    arms = {}
    for view, r in results.items():
        for o, order in enumerate(ORDERS):
            for k, readout in enumerate(('raw', 'sign')):
                policy = '_'.join((view, order, readout))
                per = r[:, o, k]
                at = (name, removed, policy)
                ref.check('B103_means', per.mean(axis=(0, 1)), ref.means.loc[at, METRICS])
                arms[policy] = per.mean(axis=1)
                if (*at, 2) in ref.curves.index:
                    for t in range(8):
                        ref.check('B103_curves', per[:, t].mean(axis=0),
                                  ref.curves.loc[(*at, 2*t+2), METRICS])
            if removed == 0 and view == 'original':
                for j, k in enumerate(('full', 'sign', 'diagonal', 'diagonal_sign')):
                    for t in range(8):
                        key = (name, (*DOPT, 'random_binary')[o], k, 2*t+2)
                        ref.check('B98', r[:, o, [0, 1, 5, 6][j], t].mean(axis=0),
                                  ref.factorial.loc[key, METRICS])
            if removed == 0 and view != 'undirected' and o < 2:
                for k, pwr in enumerate(POWERS):
                    for t in range(8):
                        key = (name, order, 'full' if view == 'original' else 'plus_state', pwr, 2*t+2)
                        ref.check('B102', r[:, o, k, t].mean(axis=0), ref.precision.loc[key, METRICS])
    for control, row in ref.effects.loc[(name, removed)].iterrows():
        compare(ref, grouping, arms['undirected_exchange_sign']-arms[control], row, 'B103')


def verify_context(ref, name, idx, menus, layout, bank, y, bb, top, original, grouping):
    starts, sizes = menus.left.to_numpy(), menus['size'].to_numpy()
    for n in (0, 8, 1, 2, 4):
        results, log = {}, []
        for j, (tag, mask, pool) in enumerate(layout):
            test = np.flatnonzero(mask)
            chosen = schedules(idx, tag, pool, np.isin(bb, top[:n]), bb, bank['original'], starts)
            if test.tolist() != original[j]['test'] or (not n and any(
                    chosen[k].tolist() != original[j]['orders'][k] for k in DOPT)):
                raise ValueError("B55 schedule or query mismatch")
            log.append((tag, test.tolist(), {k:v.tolist() for k,v in chosen.items()}))
            if n in (0, 8):
                paid = starts[np.stack(list(chosen.values()))]
                q = np.flatnonzero(np.repeat(mask, sizes))
                for view, gram in bank.items():
                    r = solve_menu(gram, paid, q, y, sizes[test], view if n == 0 else 'raw')
                    r = np.concatenate([r[:, :2], r[:, 2:].mean(axis=1, keepdims=True)], axis=1)
                    if view not in results:
                        results[view] = np.zeros((len(menus),)+r.shape[1:])
                    results[view][test] += r/20
        digest = sha256(json.dumps(log, sort_keys=True).encode()).hexdigest()
        if digest != ref.schedules_expected[name][str(n)]:
            raise ArithmeticError("B103 schedule hash mismatch")
        ref.schedules += 1
        if results:
            check_context(ref, name, n, results, grouping)
        print(name, 'B103 checked schedules, removed', n, flush=True)


def verify_omissions(ref, name, idx, menus, layout, gram, y, bb):
    """Rebuild each worst aggregate B100 donor-sublibrary outage from scratch."""
    starts, sizes = menus.left.to_numpy(), menus['size'].to_numpy()
    eligible = np.unique(np.concatenate([pool for _, _, pool in layout]))
    protocols = np.unique(menus.protocol_id, return_inverse=True)[1]
    old = ref.omissions.loc[(name, 'sublibrary')]
    worst = {old.xs((method,'full'), level=('method','decoder')).delta.idxmax() for method in DOPT}
    for bad in worst:
        result = np.zeros((len(menus), 3, 2, 8, 3))
        removed = protocols == bad
        for tag, mask, pool in layout:
            # A sublibrary can cover only part of a backbone. Filter by menu.
            chosen = schedules(idx, tag, pool, removed, bb, gram, starts)
            paid = starts[np.stack(list(chosen.values()))]
            q = np.flatnonzero(np.repeat(mask, sizes))
            r = solve_menu(gram, paid, q, y, sizes[mask], 'raw')
            result[mask] += np.concatenate([r[:, :2], r[:, 2:].mean(axis=1, keepdims=True)], axis=1)/20
        reg = result[..., 0].mean(axis=0)
        for k, arm in enumerate(DOPT):
            for j, label in enumerate(('full', 'sign')):
                row = old.loc[(bad, arm, label)]
                fixed, random = reg[k, j].mean(), reg[2, j].mean()
                ref.check('B100', [fixed, random, fixed-random, reg[k, j, -1]-reg[2, j, -1]],
                          row[['regret', 'random_regret', 'delta', 'delta_at_16']])
                ref.check('B100_menus', [removed[eligible].sum()], [row.removed_menus])


def all_schedules(pool, bb, gram, starts, top, alternate=False):
    """Split patterns recursively on the first unavailable winning backbone."""
    out = np.full((len(PATTERNS), 2, 8), -1, dtype=int)
    masks = np.array([sum(1 << i for i in s) for s in PATTERNS])
    codes = {key: 1 << i for i, key in enumerate(top)}
    blockers = np.array([codes.get(key, 0) for key in bb])

    def visit(which, forbidden):
        winners = purchases(pool[(blockers[pool] & forbidden) == 0], bb, gram, starts, alternate=alternate)
        # If no greedy or final winner vanishes then the single-pass exchange
        # also has the same intermediate winners on any further restriction.
        for flag in np.unique(blockers[winners]):
            if flag:
                gone = which[(masks[which] & flag) != 0]
                if len(gone):
                    visit(gone, forbidden | int(flag))
                    which = which[(masks[which] & flag) == 0]
        out[which] = winners

    visit(np.arange(len(PATTERNS)), 0)
    if np.any(out < 0) or np.any(blockers[out] & masks[:, None, None]):
        raise ArithmeticError("Inconsistent B104 purchases")
    return out


def verify_ranks(ref, name, menus, layout, bank, y, bb, top, grouping):
    sizes, starts = menus['size'].to_numpy(), menus.left.to_numpy()
    outcomes = np.zeros((len(menus), len(PATTERNS), len(RANK_ARMS), 3))
    for j, (_, mask, pool) in enumerate(layout):
        orders = all_schedules(pool, bb, bank['original'], starts, top)
        if name == '2020_Townsend' and j == 44:
            # Development diagnostic. At this fold a floating-point tie in
            # the first exchange step depends on the order of subtraction.
            alt = all_schedules(pool, bb, bank['original'], starts, top, alternate=True)
            ref.roundoff = dict(study=name, fold_one_based=j+1, patterns=len(PATTERNS),
                                changed_exchange_orders=int(np.any(alt[:, 1] != orders[:, 1], axis=1).sum()),
                                alternative="Use greedy covariance arithmetic for exchange as well")
        q = np.flatnonzero(np.repeat(mask, sizes))
        for t, (key, mode) in enumerate((('original','raw'), ('undirected','rank'))):
            take = orders if t == 0 else orders[:, 1:2]
            unique, inverse = np.unique(take.reshape(-1, 8), axis=0, return_inverse=True)
            r = solve_menu(bank[key], starts[unique], q, y, sizes[mask], mode).mean(axis=-2)
            if t == 0:
                outcomes[mask, :, :2] += r[:, inverse.ravel(), 0].reshape(mask.sum(), -1, 2, 3)/20
            else:
                outcomes[mask, :, 2:] += r[:, inverse.ravel()]/20
        if j % 25 == 24:
            print(name, 'B104 checked', j+1, '/ 100 folds', flush=True)
    for i, subset in enumerate(PATTERNS):
        tag = '|'.join(str(j+1) for j in subset) or 'none'
        ref.check('B104_patterns', outcomes[:, i, :, 0].mean(axis=0),
                  ref.patterns.loc[(name, tag), list(RANK_ARMS)])
    scenarios = {'intact': outcomes[:, 0], 'all_absent': outcomes[:, -1],
                 'equal_patterns': outcomes.mean(axis=1)}
    for k, arm in enumerate(RANK_ARMS):
        if arm == 'signed_rank':
            continue
        for case, values in scenarios.items():
            compare(ref, grouping, values[:, 4]-values[:, k], ref.ranks.loc[(name, case, arm)], 'B104')


def main(out, orders, threads):
    out.mkdir(parents=True, exist_ok=True)
    if threads < 1 or any(out.iterdir()):
        raise ValueError("Use a fresh output directory and positive thread count")
    old = get_orders(orders, threads)
    ref = Reference()
    ref.check('ties', midranks(np.array([[0, -1, 1, 2], [0, 0, 0, 0], [-2, 2, -2, 2]])),
              [[0, -.5, .5, 1], [0, 0, 0, 0], [-.625, .625, -.625, .625]])
    data, _ = base.frozen_inputs()
    for i, (name, total) in enumerate(base.SOURCES.items()):
        f = data[data.source == name].reset_index(drop=True)
        m = base.groups(f, total)
        layout = study.layouts(i, name, m, study.identities(f, m), [])
        bank = dict(embeddings(f[source_swap.STRUCTURE]))
        y = f.variant_y.to_numpy()
        original = old[name]['folds']
        if old[name]['pair_ids'] != f.pair_id.tolist() or len(layout) != 100:
            raise ValueError("Changed B55 inputs")
        bb = m.backbone_id.to_numpy()
        freq = Counter()
        for fold in original:
            for arm in DOPT:
                for j, p in enumerate(fold['orders'][arm]):
                    freq[bb[p]] += 8-j
        top = sorted(freq, key=lambda x: (-freq[x], x))[:8]
        grouping = weights(m, i)
        verify_context(ref, name, i, m, layout, bank, y, bb, top, original, grouping)
        verify_omissions(ref, name, i, m, layout, bank['original'], y, bb)
        verify_ranks(ref, name, m, layout, bank, y, bb, top, grouping)
    if ref.schedules != 10 or ref.counts['B104_patterns'] != 3584:
        raise ArithmeticError("Missing validation cases")
    result = dict(status='OK', code_sha256_lf=sha256(Path(__file__).read_bytes().replace(b'\r\n', b'\n')).hexdigest(),
                  b55_crlf=B55, source_blobs=base.ARCHIVE, checked_schedules=ref.schedules,
                  roundoff=ref.roundoff, checks=ref.counts, largest_absolute_error=ref.max_gap, tolerance=1e-10,
                  reference_sha256_lf=ref.digests)
    (out/'status.json').write_text(json.dumps(result, indent=2)+'\n', encoding='utf-8')
    print('REFERENCE_CONTEXT_VERIFIED', dict(ref.counts), ref.max_gap, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--orders', type=Path)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--threads', type=int, default=1)
    args = parser.parse_args()
    with threadpool_limits(limits=args.threads):
        main(args.out, args.orders, args.threads)
