"""Figures 6–8 of the extended study. Use saved decisions and reported outcomes only."""
import ast
import json
from matplotlib.patches import FancyBboxPatch
from figures import base, axes2, title, finish, csv, legend, ink, teal, blue, coral, muted, grid, plt, np

labels=['Sites','Formula','Boiling','Melting','Index','Syrres']
keys=['site','logp','tb','tm','ri','syr']

def forests():
    t=csv('advance/forest/out/summary.csv')
    def arm(z): return t[t.arm==z].set_index('task').loc[keys]
    f,g=arm('forest'),arm('flex')
    c=csv('advance/calibration/out/summary.csv').set_index('task').loc[keys]
    assert (g.reads==f.reads).all() and np.allclose(c.flex,g.loss)
    fig,(a,b)=axes2(8.2,2.55,.29)
    x=np.arange(6)
    for ax in [a,b]:
        ax.set_xticks(x,labels,rotation=25,ha='right')
        ax.set_xlim(-.55,5.55)
        ax.axhline(0,color=muted,lw=.85)
    title(a,'a   Difference from integrated design')
    a.bar(x-.18,100*(f.bound/g.bound-1),.34,label='Model risk',color=teal)
    a.bar(x+.18,100*(f.loss/g.loss-1),.34,label='Observed regret',color=coral)
    a.set_ylabel('Relative change (%)')
    a.set_ylim(-23,77)
    legend(a,loc='upper center',ncol=2,columnspacing=1.4)
    title(b,'b   Effect of preserving group budgets')
    for col,color,marker,name in [('forest',coral,'o','Forest'),('flex_counts',blue,'D','Forest order only')]:
        y=100*(c[col]/c.flex-1)
        b.scatter(x,y,color=color,label=name,s=34,marker=marker,zorder=5)
    b.vlines(x,100*(c.flex_counts/c.flex-1),100*(c.forest/c.flex-1),color='#9FBCCA',lw=1.3)
    b.set_ylim(-8,77)
    b.set_ylabel('Change in regret (%)')
    legend(b,loc='upper center',ncol=2,columnspacing=1.3,handletextpad=.3)
    finish(fig,'forest')

def positions():
    d=csv('advance/positions/out/summary.csv').pivot(index='src',columns='arm',values='regret').loc[['site','aq']]
    fig,(a,b)=axes2(8.3,2.65,.24)
    title(a,'a   Two readings per group')
    for j,(policy,tint,name) in enumerate([('random_pair',muted,'Uniform'),('top2',teal,'Ridge'),('far',blue,'Diverse')]):
        x=np.arange(2)+(j-1)*.255
        a.bar(x,d[policy],width=.23,color=tint,label=name)
        for xx,v in zip(x,d[policy]): a.text(xx,v+.004,f'{v:.3f}'.lstrip('0'),ha='center',fontsize=8.3)
    a.set_xticks([0,1],['log P  ·  378 groups','log S  ·  79 groups'])
    a.set_ylim(0,.218)
    a.set_ylabel('Mean regret (log units)')
    a.legend(loc='upper center',frameon=False,ncol=3,fontsize=8.3,handlelength=1.25,columnspacing=1.1)
    p=base/'advance/peptide'
    g=json.loads((p/'plans/r2.json').read_text())['groups'][0]
    v=next(ast.literal_eval(n.value) for n in ast.parse((p/'verify.py').read_text()).body
           if isinstance(n,ast.Assign) and getattr(n.targets[0],'id','')=='data')
    b.axis('off')
    title(b,'b   Permutations in a cyclic heptapeptide')
    b.set(xlim=(-.65,4.65),ylim=(-.75,3.3))
    for j,s in enumerate(['ID','Site 2','Site 3','Site 4','log Papp']):
        b.text(j,2.92,s,ha='center',va='center',color=muted,fontsize=8.5)
    for i,(name,seq) in enumerate(zip(g['names'],g['seq'])):
        y=2.20-.86*i
        b.text(0,y,name,ha='center',va='center',fontweight='bold')
        b.text(4,y,f'{v[name]/100:.2f}'.replace('-', '−'),ha='center',va='center',fontweight='bold')
        for j,res in enumerate(seq[1:4],1):
            color,abbr={'L-Ala':(blue,'Ala'),'L-Phe(4-CF3)':(teal,'Phe*'),'L-hPhe':(coral,'hPhe')}[res]
            b.add_patch(FancyBboxPatch((j-.45,y-.31),.90,.62,boxstyle='round,pad=0,rounding_size=.06',lw=0,facecolor=color))
            b.text(j,y,abbr,ha='center',va='center',color='white',fontsize=9)
    b.text(2,-.37,'Fixed sites 1, 5, 6 and 7    •    Phe* = Phe(4-CF₃)',color=muted,ha='center',fontsize=8.1)
    finish(fig,'positions')

def guard():
    d=csv('advance/price/results/summary.csv')
    t=d[(d.r==.05)&(d['mode']=='KG')].sort_values('products')
    q=csv('advance/fair/out/summary.csv').pivot(index='task',columns='policy',values='loss').loc[['A_P','esol','lipo','0390','0391','0186']]
    fig,(a,b)=axes2(8.1,2.5,.35)
    title(a,'a   Holding the measurement list fixed')
    a.plot(t.products,t.baseline_omit,'o-',color=coral,label='Original',ms=4.5)
    a.plot(t.products,t.hedge_omit,'s-',color=teal,label='Randomized',ms=4)
    a.axhline(.02,lw=1.2,color=ink,ls='--')
    for col,x,color,dy in [('baseline_omit',39,coral,11),('hedge_omit',34,teal,-18)]:
        y=t[t.products==x][col].iloc[0]
        a.annotate(str(x),(x,y),xytext=(0,dy),textcoords='offset points',ha='center',fontsize=9,color=color,fontweight='bold')
    a.set(xticks=[16,21,26,31,36,41],ylim=(.006,.061),xlabel='Products measured across eight teams',ylabel='Worst seven-team mean')
    legend(a,loc='upper right')
    title(b,'b   Protecting every group in expectation')
    z=100*(q.quarter/q.mix-1)
    b.axhline(0,color=muted,lw=.85)
    b.bar(range(6),z,.65,color=[teal if t<0 else coral for t in z])
    b.set_xticks(range(6),['Melting','Solubility','log D','NIH','MCE','METLIN'],rotation=25,ha='right')
    b.set_ylim(-35,27)
    b.set_ylabel('Regret vs simple mixture (%)')
    for i,u in enumerate(z):
        b.text(i,u+(1.6 if u>0 else -2),f'{u:+.1f}',ha='center',va='bottom' if u>0 else 'top',fontsize=8.3)
    finish(fig,'guard')

if __name__=='__main__':
    forests()
    positions()
    guard()
