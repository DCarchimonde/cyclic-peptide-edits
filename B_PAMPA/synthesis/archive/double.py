"""Offline sensitivity analysis of two reads per parent, given both single edits.

Use parent and single responses to select a pair of double products. Only
then reveal their double responses. Score choices against the other doubles
in the same menu. Menus are retrospective decisions, with no cross-menu
information exchange or reassignment of costs.
"""
from collections import Counter, defaultdict
from random import Random
from decimal import Decimal as D
import csv
from itertools import combinations, groupby
import json
from operator import itemgetter
from pathlib import Path
from statistics import mean, median
import sys
import argparse

HOME = Path(__file__).resolve().parent
BASE = HOME.parents[1]
sys.path.insert(0, str(BASE / "scripts"))
from measured_squares import PANEL, frozen_rows, measured_squares
from square_selection import TASK, products

def reconstruct():
    sha = json.loads((BASE/'results/pairs/summary.json').read_text())['edges_sha256']
    edges,_ = frozen_rows(BASE/'results/pairs/edits.csv', sha)
    squares = []
    for key, group in groupby(edges, itemgetter(*PANEL)):
        hits, skipped = measured_squares(key, group)
        assert not skipped
        squares.extend(hits)
    assert len(squares) == 583
    assert len({r['parent'] for r in squares}) == 486
    assert len({r['double'] for r in squares}) == 508
    assert median(abs(r['excess_vs_additivity']) for r in squares) == D('.34')
    assert sum(r['gain_vs_best_single'] > 0 for r in squares) == 339
    assert Counter(s['source'] for s in squares) == {
        '2020_Townsend':439, '2021_Kelly':140,'2015_Wang':3,'2020_Le Roux':1}
    return squares

def plans(scores):
    # A pair containing the two leading scores maximizes their sum.
    idx = tuple(range(len(scores)))
    pairs = list(combinations(idx, 2))
    tops = tuple(i for i,s in enumerate(scores) if s == max(scores))
    best = max(scores[i]+scores[j] for i,j in pairs)
    return tops, {
        "top_two":[p for p in pairs if sum(scores[k] for k in p)==best],
        "random_pair":pairs,
        # A uniformly chosen top score, then a uniform remaining index.
        "random_challenger":[(i,j) for i in tops for j in idx if i != j]
    }

def update(tops, pair, observed, radius):
    assert set(observed)==set(pair)
    winner=max(pair,key=observed.get)
    return tuple(winner if i in observed and observed[winner]-observed[i]>2*radius
                 else i for i in tops)

def evaluate(squares):
    ledger=[]
    for key, group in groupby(sorted(squares,key=itemgetter(*TASK)),itemgetter(*TASK)):
        opts=products(group)
        if len(opts)<2: continue
        scores=[r["additive_singles"] for r in opts]
        tops,design=plans(scores)
        y=[r['target'] for r in opts]
        loss=lambda selection: mean(max(y)-y[i] for i in selection)
        base=loss(tops)
        row=dict(zip(TASK,key))
        row.update(n=len(y), products=' '.join(o['product'] for o in opts),
                   additive=base,uniform=loss(range(len(y))))
        for policy,pairs in design.items():
            for r in [D('0'),D('0.05'),D('0.10')]:
                losses=[]
                for p in pairs:
                    measured={i:y[i] for i in p}
                    selected=update(tops,p,measured,r)
                    after=loss(selected)
                    # Separate accounting by the amount transferred.
                    gain=mean(max(measured.values())-y[i]
                            if i in p and max(measured.values())-y[i]>2*r else D(0)
                            for i in tops)
                    assert abs(base-after-gain)<D('1e-20') and after<=base
                    losses.append(after)
                label=policy if not r else f"{policy}_r{int(100*r):02d}"
                row[label]=mean(losses)
        ledger.append(row)
    assert len({r['parent'] for r in ledger}) == len(ledger)==73
    assert Counter(r['n'] for r in ledger)=={2:50,3:22,4:1}
    assert all(row['top_two']==0 for row in ledger if row['n']==2)
    return ledger

def summarize(ledger):
    for name,group in [('all',ledger),('binary',[r for r in ledger if r['n']==2]),
                       ('incomplete',[r for r in ledger if r['n']>2])]:
        for study in ['all']+sorted(set(r['source'] for r in group)):
            rows=[r for r in group if study=='all' or r['source']==study]
            res=dict(group=name,study=study,parents=len(rows),
                     slots=sum(r['n'] for r in rows),
                     products=len({(r['source'],r['protocol_id'],m) for r in rows for m in r['products'].split()}),
                     backbones=len({r['backbone_id'] for r in rows}),
                     improved=sum(r['additive']>r['top_two'] for r in rows),
                     strict_wins_vs_challenger=sum(r['random_challenger']>r['top_two'] for r in rows),
                     strict_losses_vs_challenger=sum(r['random_challenger']<r['top_two'] for r in rows))
            for label in ledger[0]:
                if isinstance(ledger[0][label],D):
                    res[label]=mean(r[label] for r in rows)
            yield res

def uncertainty(squares, ledger):
    larger = [r for r in ledger if r['n']>2]
    parents = {r['parent'] for r in larger}
    singles = {r[k] for r in squares if r['parent'] in parents for k in ('single_a','single_b')}
    doubles = {t for r in larger for t in r['products'].split()}
    assert (len(parents),len(singles),len(doubles)) == (23,70,70)
    assert len(parents | singles | doubles) == 163
    # Replacing all double outcomes must preserve the score and the planned pair.
    subset = [r for r in squares if r['parent'] in parents]
    for p in parents:
        group = [r for r in subset if r['parent']==p]
        def plan(rows):
            candidates=products(rows)
            return [r['product'] for r in candidates],plans([r['additive_singles'] for r in candidates])
        assert plan(group)==plan([dict(r,y_double=D("999")) for r in group])
    grouped = defaultdict(list)
    for r in larger:
        grouped[r['backbone_id']].append(float(r['top_two']-r['random_challenger']))
    assert len(grouped)==22
    rng = Random(20261214)
    draws = sorted(mean(x for cluster in rng.choices(list(grouped.values()),k=len(grouped))
                        for x in cluster) for _ in range(20000))
    return [dict(seed=20261214,draws=len(draws),backbones=len(grouped),parents=len(parents),
                 singles=len(singles),doubles=len(doubles),
                 difference=float(mean(r['top_two']-r['random_challenger'] for r in larger)),
                 lower=round(draws[499],10),upper=round(draws[19499],10))]

def serialize(rows):
    import io
    text=io.StringIO()
    w=csv.DictWriter(text,fieldnames=list(rows[0]),lineterminator='\n')
    w.writeheader()
    for r in rows:
        w.writerow({k:format(v,'.10f') if isinstance(v,D) else v for k,v in r.items()})
    return text.getvalue()

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,help='write CSVs to a new directory, or omit to verify the archive')
    args=ap.parse_args()
    squares=reconstruct()
    ledger=evaluate(squares)
    summary=list(summarize(ledger))
    if args.out is not None:
        args.out.mkdir(parents=True,exist_ok=False)
    for name,rows in [('double_by_parent.csv',ledger),('double_summary.csv',summary),
                      ('double_bootstrap.csv',uncertainty(squares,ledger))]:
        txt=serialize(rows)
        if args.out is not None:
            (args.out/name).write_text(txt,encoding='utf8',newline='')
        else:
            assert txt==(HOME/name).read_text(encoding='utf8'),name
    print(serialize(summary),end='')

if __name__=="__main__":main()
