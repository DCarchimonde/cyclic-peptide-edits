"""Synthetic exhaustive check for the fixed-set departure lemma. No molecular data."""
from itertools import product
from collections import Counter
import json
states=range(3)
profiles=list(product(states,repeat=4))
fixed={0,1,2}
tot=0
counts=Counter()
# First read 0. Each second choice depends on the first value.
# Each third choice depends on the first two values. No rereads.
for second in product((1,2,3),repeat=3):
 for bits in product((0,1),repeat=9):
  third={(x,y):sorted({1,2,3}-{second[x]})[bits[3*x+y]] for x,y in product(states,repeat=2)}
  gains=[];floor=2
  for t in profiles:
   j=second[t[0]];k=third[t[0],t[j]]
   if j==3:floor=min(floor,t[0])
   elif k==3:floor=min(floor,max(t[0],t[j]))
   gains.append(max(t[0],t[j],t[k])-max(t[:3]))
  assert max(gains)==2-floor and min(gains)==floor-2
  counts[floor]+=1;tot+=1
assert tot==13824
print(json.dumps(dict(trees=tot,profiles_per_tree=len(profiles),cases=tot*len(profiles),by_c=dict(sorted(counts.items()))),indent=2))
