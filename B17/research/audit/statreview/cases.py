"""Document four strict Papp examples from rank order, purchase IDs and ChEMBL values."""
from replay import options,load,read,write,chembl
import math
arg=options()
e=arg.base/'E17'
plans=load(e/'strict/plans/PappExtra.json')
scores,docs=chembl(arg.base,'PappStrict')
roster={int(r['activity_id']):r for r in read(e/'strict/final_roster.csv')}
meta={r['assay']:r for r in read(e/'m15/transfer/metadata.csv')}
case_rows=[]
for j,group in enumerate(plans['groups']):
 y=[scores[i] for i in group]
 def choice(name):return max(plans['plans'][name][0]['sets'][j] or [0],key=y.__getitem__)
 f,w=choice('mean'),choice('whole')
 top=max(range(len(y)),key=y.__getitem__)
 if y[w]<y[f]<y[top]:
  assay=roster[group[0]]['assay']
  assert len({docs[i] for i in group})==len({roster[i]['assay'] for i in group})==1
  assert plans['plans']['mean'][0]['sets'][j]==[0,1] and not plans['plans']['whole'][0]['sets'][j]
  row=dict(strict_group=j+1,assay=assay,document=docs[group[0]],doi_from_ChEMBL=meta[assay]['doi'],n=len(group))
  for name,idx in [('whole',w),('flexible',f),('maximum',top)]:
   row[name+'_activity']=group[idx];row[name+'_Papp']=round(math.sinh(y[idx]),9)
  row.update(whole_regret=y[top]-y[w],flexible_regret=y[top]-y[f],gain=y[f]-y[w])
  case_rows.append(row)
assert [row['strict_group'] for row in case_rows]==[38,44,62,79]
assert len({r['document'] for r in case_rows})==4
print('Regret recovered on four joint misses',sum(row['gain'] for row in case_rows))
write(arg.out/'cases.csv',case_rows)
