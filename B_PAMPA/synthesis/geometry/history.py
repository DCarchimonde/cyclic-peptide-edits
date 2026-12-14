"""Run from B_PAMPA. Uses the 4b9458f input files.
Python 3.9+, standard library only. Does not refit or change the selected products.
"""
from pathlib import Path
from collections import defaultdict, Counter
import csv, hashlib
from statistics import mean

base = Path("results/closure/strict_pricing")
expected = {
    "inputs/slots.csv": "82df0ea434d78a260419090566de21ccb72e62a0",
    "inputs/outcomes.csv": "9dd4d7558e7c577e65f623bcf1014f585b3e585a",
    "results/cells.csv": "1327567bee9b55aeba2a1a07ab30913e8aef041d",
}
def read(name):
    f = base / name
    data = f.read_bytes().replace(b"\r\n", b"\n")
    sha = hashlib.sha1(b"blob %d\0" % len(data) + data).hexdigest()
    assert sha == expected[name], f"Unexpected input {name}"
    with f.open(encoding="utf-8", newline="") as inp:
        return list(csv.DictReader(inp))

values = {r["pair_id"]: int(r["centered_ticks"])/100 for r in read("inputs/outcomes.csv")}
groups = defaultdict(list)
products = {}
observed = {}
for r in read("inputs/slots.csv"):
    i = r["pair_id"]
    key = (r["source"], r["variant"])
    assert observed.setdefault(key, values[i]) == values[i]
    products[i] = key
    groups[r["group_id"]].append(r)
groups = {k:g for k,g in groups.items() if len({r["ly_hours"] for r in g}) == 1}
assert Counter(map(len,groups.values())) == {2:17,3:3,5:1}
assert len({products[r["pair_id"]] for g in groups.values() for r in g}) == 42
sources, backbones, counts = defaultdict(set), defaultdict(set), Counter()
for g in groups.values():
    r = g[0]
    t, s, b = r["cluster"], r["source"], r["backbone"]
    sources[t].add(s)
    backbones[t,s].add(b)
    counts[t,s,b] += 1

rows, changed, errors = [], [], []
for cell in read("results/cells.csv"):
    if (cell["pool"],cell["policy"],float(cell["radius"])) != ("matched_Ly_time","safe",0):
        continue
    t, cap = cell["team"], int(cell["cap"])
    bought = {products[i] for i in cell["bought"].split()}
    assert len(bought) == int(cell["items"])
    start = complete = partial = total_weight = 0.
    for gid, g in groups.items():
        if g[0]["cluster"] != t:
            continue
        s, b = g[0]["source"], g[0]["backbone"]
        w = 1 / (len(sources[t]) * len(backbones[t,s]) * counts[t,s,b])
        total_weight += w
        scores = {r["pair_id"]:float(r["prior"]) for r in g}
        top = [i for i in scores if scores[i] >= max(scores.values()) - 1e-7]
        seen = {i for i in scores if products[i] in bought}
        best = max(values[i] for i in scores)
        before = mean(best-values[i] for i in top)
        # For point readings, mass on measured products moves to the measured best.
        after = mean(best - (max(values[j] for j in seen) if i in seen else values[i])
                     for i in top)
        whole = len(seen) == len(g)
        start += w*before
        complete += w*(0 if whole else before)
        partial += w*after
        if not whole and after < before-1e-10:
            changed.append((gid,t,cap,len(seen),len(g),w*(before-after)))
    assert abs(total_weight-1) < 1e-12
    errors.extend([abs(start-float(cell["baseline"])), abs(partial-float(cell["regret"]))])
    rows.append((t,cap,len(bought),start,complete,partial,complete-partial))

assert len(rows) == len(set(x[:2] for x in rows)) == 64
assert len(sources) == 8 and max(errors) < 1e-10
def stats(subset):
    return [mean(r[k] for r in subset) for k in (3,4,5,6)]
a,b,c,d = stats(rows)
print("Prior / complete groups only / partial use / additional reduction:",a,b,c,d)
print("Relative to complete groups only, share of total:",d/b,d/(a-c))
print("Distinct groups improved by partial use:",len(set(r[0] for r in changed)))
print("Largest absolute discrepancy from archived team results:",max(errors))
for cap in range(2,17,2):
    data = [r for r in rows if r[1]==cap]
    print("Cap",cap,"total products",sum(r[2] for r in data),"results",stats(data))
for t in sorted(sources):
    print("Remove",t,"extra gain",stats([r for r in rows if r[0]!=t])[3])

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--out',type=Path)
    opts=parser.parse_args()
    if opts.out:
        opts.out.mkdir(exist_ok=True,parents=True)
        for key,names,table in [('history','team cap products prior complete partial extra',rows),
                ('benefit','group team cap read size weighted_gain',changed)]:
            with (opts.out/(key+'.csv')).open('w',newline='') as f:
                w=csv.writer(f,lineterminator='\n')
                w.writerow(names.split())
                w.writerows(table)
