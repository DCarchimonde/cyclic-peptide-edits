"""Check table rows, selected estimates, figure references and compiled documents."""
import argparse
import csv
from decimal import Decimal, ROUND_HALF_UP
import json
from pathlib import Path
import re
import fitz

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'results/value'
PAPER = ROOT / 'manuscript'


def read(name, **conditions):
    with (DATA / name).open(encoding='utf-8', newline='') as stream:
        return [row for row in csv.DictReader(stream)
                if all(row[k] == v for k, v in conditions.items())]


def one(name, **conditions):
    row, = read(name, **conditions)
    return row


def rounded(value, digits):
    return str(Decimal(value).quantize(Decimal(10) ** -digits, rounding=ROUND_HALF_UP))


def checks():
    tex = (PAPER / 'value.tex').read_text(encoding='utf-8')
    names = {'Agreement': 'leading', 'G, nested optimum': 'G_nested', 'G, greedy': 'G_greedy',
             'Sequential knowledge gradient': 'KG', 'V, nested optimum': 'V_nested',
             'Pair gain, nested optimum': 'pair_gain_nested', 'V, greedy': 'V_greedy',
             'D-opt, greedy': 'greedy', 'D-opt, exchange': 'exchange'}
    table = {label: one('baselines/estimates.csv', experiment='external', cutoff='all', policy=policy)
             for label, policy in names.items()}
    for name, prior in [('Historical NH prediction', 'NH'), ('Uniform', 'flat')]:
        table[name] = one('budget/summary.csv', arm='external', cut='all', prior=prior,
                          price='1', policy='free')
    rows = [x.split(' & ') for x in tex.splitlines() if re.search(r' & \.[0-9]{5} & ', x)]
    assert len(rows) == len(table) and {r[0] for r in rows} == set(table)
    for label, paid, loss, hit in rows:
        record = table[label]
        assert paid == ('9' if label in names else '0'), label
        assert loss == rounded(record['regret'], 5)[1:], label
        assert hit.split()[0] == rounded(record['hit'], 3)[1:], label

    manifest = read('formula/frozen/manifest.csv')
    totals = {}
    for src in sorted({r['source'] for r in manifest}):
        subset = [r for r in manifest if r['source'] == src]
        totals[src] = [len({r['group_id'] for r in subset}), len(subset)]
    assert len(totals) == 6 and len(manifest) == 40
    row2 = [s.split(' & ') for s in tex.splitlines() if ' & ' in s and r'\href{' in s]
    assert len(row2) == len(totals)
    for fields, (source, counts) in zip(row2, totals.items()):
        year, surname = source.split('_', 1)
        assert year in fields[0] and surname[-4:] in fields[0]
        assert list(map(int, fields[1:3])) == counts
    highlighted = {}

    def check(key, row, field='regret', digits=5):
        v = rounded(row[field], digits)
        assert v in tex, (key, v)
        highlighted[key] = v

    for src in ['2020_Townsend', '2021_Kelly']:
        r = one('scale/partial_curves.csv', source=src, policy='partial_bound', budget='1/2')
        check(src + '_partial', r)
        check(src + '_complete_only', r, 'regret_full_only')
    for method in ['complete', 'exposure', 'safe']:
        check('eight_groups_' + method, one('protected/summary.csv', arm='external', prior='NH',
                                            price='1', radius='0', policy=method))
        for scope in ['local', 'pooled']:
            r = one('formula/results/quarter.csv', ordering='forward', prior='kernel',
                    scope=scope, radius='0', policy=method)
            check(scope + '_' + method, r)
            if scope == 'local' and method == 'safe':
                for key, digits in [('baseline', 5), ('hit', 3), ('prior_hit', 3)]:
                    check(scope + '_' + key, r, key, digits)
    for rad in ['2', '3']:
        refs = read('formula_ref/prefixes.csv', radius=rad)
        assert len(refs) == 3 and len({r['regret'] for r in refs}) == 1
        if rad == '2':
            check('isomer_reference', refs[0])
    for method in ['gaussian', 'exposure', 'coverage']:
        r = one('freesolv/summary.csv', radius='zero', percent='25', policy=method)
        check('FreeSolv_' + method, r)
        if method == 'gaussian':
            check('FreeSolv_prior', r, 'baseline')
            check('FreeSolv_hit', r, 'hit', 3)
    rep = json.loads((DATA / 'formula/results/cooper.json').read_text())['variability']
    assert f"{rep['n_valid_wells']} filtered wells" in tex
    assert f"{100 * rep['median_filtered_well_cv']:.1f}%" in tex.replace(r'\%', '%')
    figures = re.findall(r'\\fig\{1\}\{(value_\w+)\}', tex)
    assert len(set(figures)) == 5
    for fig in figures:
        with fitz.open(PAPER / 'figures' / (fig + '.pdf')) as pdf:
            assert len(pdf) == 1 and pdf[0].get_drawings()
    docs = {}
    for file, pages in [('Measurement_Value.pdf', 19), ('shared_minimax.pdf', 6)]:
        with fitz.open(PAPER / file) as pdf:
            body = ' '.join(p.get_text() for p in pdf)
            assert len(pdf) == pages and '??' not in body and '[?]' not in body
            if pages == 19:
                assert all(f'Figure {n}.' in body for n in range(1, 6))
                assert all(x in body for x in highlighted.values())
            docs[file] = len(pdf)
    return {'tables_rows': [len(rows), len(row2)], 'text_numeric_spot_checks': highlighted,
            'sources': totals, 'figures': figures, 'pages': docs}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError('Enable assertions')
    report = json.dumps(checks(), indent=2, sort_keys=True, ensure_ascii=False) + '\n'
    if args.out:
        args.out.write_text(report, encoding='utf-8')
    else:
        print(report, end='')
