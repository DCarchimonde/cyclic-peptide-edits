"""Check placement and precision of selected estimates in the compiled paper."""
from pathlib import Path
import fitz
import pandas as pd

if not __debug__:raise RuntimeError('Enable assertions')
root=Path(__file__).resolve().parents[1]
m=root/'manuscript'
c=root/'results/closure'
p=c/'strict_pricing'
with fitz.open(m/'Budgeted_Decisions.pdf') as doc:
    assert len(doc)==11
    pages={i+1:" ".join(page.get_text().replace('−','-').split()) for i,page in enumerate(doc)}
    for k,name in enumerate(['components','peptides','transfer','repeat','bound'],1):
        assert f'Figure {k}.' in pages[k+2]
        with fitz.open(m/'budget_figures'/(name+'.pdf')) as fig:
            assert len(fig)==1 and fig[0].get_drawings() and not fig[0].get_images()
with fitz.open(m/'protection.pdf') as doc:assert len(doc)==6
checks=[]
def number(pg,x,dec=5):
    val=f'{x:.{dec}f}'
    assert val in pages[pg],(pg,val)
    checks.append((pg,val))
def table(folder,name):
    return pd.read_csv(folder/(name+'.csv'))
v=table(p/'results','over_caps').query("pool=='matched_Ly_time' and radius==0").set_index('policy')
for pg,dec in [(1,5),(4,6)]:
    number(pg,v.baseline.iloc[0],dec)
    for pol in ('direct','safe'):number(pg,v.loc[pol,'mean_regret'],dec)
for pol in ('exposure','complete'):number(4,v.loc[pol,'mean_regret'],6)
number(4,v.baseline.iloc[0]-v.loc['safe','mean_regret'],6)
z=table(p/'results','profiles').query("pool=='matched_Ly_time' and policy=='direct' and radius==0").set_index('cap')
for k in [4,6]:
    number(8,z.loc[k,'mean_regret'])
    assert f"{int(z.loc[k,'total_CNY']):,}" in pages[8]
number(8,z.loc[4,'max_delete_one'])
s=table(c/'macro/scored','scores').query("fit=='historical' and radius==0 and cap==173").set_index('method')
for rule in ['integrated','coverage','exposure','bound','margin']:
    number(5,s.loc[rule,'regret'])
    number(5,s.loc[rule,'hit'])
for k in ('gain','gain_from_partial'):number(5,s.loc['integrated',k])
anchor=table(c/'macro/anchor','anchor_scores').query("fit=='historical' and method=='anchor' and cap==173").iloc[0]
number(5,anchor.regret)
number(5,anchor.regret-s.loc['integrated','regret'])
number(1,s.loc['integrated','regret'])
r=table(c/'repeat','filter_reversals').query("series=='both'").iloc[0]
assert all(k in pages[6] for k in [f'{r.comparisons} comparisons',f'in {r.unfiltered} comparisons'])
q=table(c/'repeat','matched_pool').query("table=='S4' and r==0").iloc[0]
for k in ['prior_regret','repeat_regret']:number(6,q[k])
b=table(p/'bounds','repeat_thresholds')
for key in ['low','high']:
    for x in b[(b.policy=='full_minimax')|((b.policy=='direct')&(b.cap_per_team.isin([4,6]))&(b.criterion=='all_deletions'))][key]:
        number(7,x)
t=table(p/'bounds','repeat_profiles').query("policy=='direct' and half_width==.01").set_index('cap_per_team')
number(7,t.loc[4,'worst_mean'])
for k in [4,6]:number(7,t.loc[k,'worst_omit_one'])
print('BUDGET_PAPER_OK',len(set(checks)),'distinct rounded page estimates, five vector figures, two PDFs')
