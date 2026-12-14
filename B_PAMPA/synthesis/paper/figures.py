"""Make the five article figures. Run from any directory, with RDKit and Matplotlib."""
import io
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Chem import rdDepictor
base=Path(__file__).resolve().parent.parent
out=base/'paper'/'figures';out.mkdir(exist_ok=True)
ink,teal,blue,coral,muted,grid='#102F48','#007B75','#347EB2','#C15B34','#55707F','#DCE7ED'
plt.rcParams.update({'font.size':8.7,'font.family':'DejaVu Sans','text.color':ink,'axes.labelcolor':ink,
    'xtick.color':muted,'ytick.color':muted,'axes.spines.top':False,'axes.spines.right':False,
    'axes.edgecolor':'#ADBFCC','xtick.major.size':2,'ytick.major.size':2,'pdf.fonttype':42,
    'axes.titleweight':'bold','axes.titlecolor':ink,'axes.titlesize':10,'axes.axisbelow':True,'lines.linewidth':1.9})
def csv(p,**kw):return pd.read_csv(base/p,**kw)
def title(ax,s):
    ax.set_title(s,loc='left',pad=10)
def finish(fig,name):
    fig.savefig(out/(name+'.pdf'),bbox_inches='tight',pad_inches=.055,dpi=440,metadata={'CreationDate':None})
    plt.close(fig)
def axes2(width=7.6,height=2.56,gap=.38):
    f,a=plt.subplots(1,2,figsize=(width,height))
    f.subplots_adjust(wspace=gap)
    for ax in a:ax.grid(axis='y',color=grid,lw=.7)
    return f,a
def legend(a,**kw):a.legend(frameon=False,fontsize=8.2,handlelength=1.5,labelspacing=.42,**kw)
def chemistry():
    d=csv('../results/pairs/edits.csv')
    x=d[d.parent_id=='mol_421b7b5ed208774e9f'].sort_values('parent_n_idx')
    assert x.parent_residue_1based.tolist()==[3,4,6] and np.allclose(x.variant_y,[-5.85,-5.73,-5.34])
    mol=Chem.MolFromSmiles(x.parent_smiles.iloc[0])
    rdDepictor.Compute2DCoords(mol)
    draw=rdMolDraw2D.MolDraw2DCairo(1310,1090); opts=draw.drawOptions()
    opts.useBWAtomPalette();opts.annotationFontScale=.93;opts.padding=.05;opts.bondLineWidth=3.4
    idx=x.parent_n_idx.tolist()
    for i,n in zip(idx,[3,4,6]):mol.GetAtomWithIdx(i).SetProp('atomNote',str(n))
    colors={i:(.54,.88,.83) for i in idx}
    draw.DrawMolecule(mol,highlightAtoms=idx,highlightAtomColors=colors,highlightBonds=[],highlightAtomRadii={i:.44 for i in idx})
    draw.FinishDrawing()
    fig,aa=plt.subplots(1,2,figsize=(7.6,3.15),gridspec_kw={'width_ratios':[1.14,1]})
    fig.subplots_adjust(wspace=.23)
    a,b=aa
    a.imshow(plt.imread(io.BytesIO(draw.GetDrawingText()),format='png'));a.axis('off')
    title(a,'a   Parent 5085 and three NH sites')
    title(b,'b   Which double ranks first?')
    indices=[(1,2),(0,2),(0,1)]
    for (i,j),u,v,c,s in zip(indices,['4 + 6','3 + 6','3 + 4'],[5118,5114,5113],[coral,teal,muted],[.021,-.018,0]):
        rows=d[d.parent_id.isin([x.variant_id.iloc[i],x.variant_id.iloc[j]])&(d.variant_record_ids==f'CycPeptMPDB_record:{v}')]
        assert len(rows)==2
        y=rows.variant_y.iloc[0];pred=x.variant_y.iloc[i]+x.variant_y.iloc[j]-x.parent_y.iloc[0]
        b.plot([0,1],[pred,y],color=c,marker='o',ms=5,ls='--' if v==5113 else '-')
        b.text(-.06,pred+s,f'{u}    {pred:.2f}',color=c,ha='right',va='center',weight='bold',fontsize=8.6)
        b.text(1.06,y,f'{y:.2f}',color=c,ha='left',va='center',weight='bold')
    b.set(xlim=(-1.22,1.54),ylim=(-6.04,-5.02),xticks=[0,1],xticklabels=['Additive','Recorded'],yticks=[])
    b.spines['left'].set_visible(False);b.text(.02,.01,'log₁₀ permeability',transform=b.transAxes,fontsize=8,color=muted)
    finish(fig,'chemistry')
def design():
    f,(a,b)=axes2(gap=.40)
    t=csv('geometry/out/laws.csv')
    title(a,'a   Worst-case share of full gain')
    for i,c,n in [(1,teal,'One leader'),(2,blue,'Two tied'),(5,coral,'All tied')]:
        z=t[(t['size']==5)&(t.leaders==i)]
        a.plot(z.reads,100*z.lp,marker='o',ms=4.3,color=c,label=n)
    a.set(xlabel='Reads in a group of five',ylim=(0,106),yticks=[0,25,50,75,100],xticks=[2,3,4,5],ylabel='Guaranteed share (%)')
    legend(a,loc='upper left')
    title(b,'b   Two reads in each larger group')
    v=csv('geometry/out/paired_summary.csv')
    for j,(k,n,c,m) in enumerate([('all_pairs','Any pair',muted,'o'),('supported_pairs','Pair touching a leader',teal,'s'),('leaders','Two highest scores',coral,'^')]):
        b.scatter(np.arange(3)+(j-1)*.139,v[k],color=c,s=35,label=n,marker=m,zorder=4)
    b.set(xticks=[0,1,2],xticklabels=['Townsend\n85','Kelly\n59','Rzepiela\n114'],ylabel='Mean regret (log units)',ylim=(.06,.42),xlim=(-.44,2.4))
    legend(b,loc='upper left')
    finish(f,'design')
def purchases():
    f,(a,b)=axes2(gap=.39)
    t=csv('reference/results/summary.csv');t=t[(t.pool=='drop_mixed')&(t.prior=='NH')]
    title(a,'a   When target prices rise')
    for k,c,n,ls in [('raw',muted,'No reads','--'),('joint_KG',coral,'Joint KG','-'),('joint_V',teal,'Joint V','-')]:
        z=t[t.policy==k].sort_values('price')
        a.plot(z.price,z.regret,marker='o' if k!='raw' else '',ms=4.8,color=c,label=n,ls=ls)
    a.set(xticks=[1,2,3,4,8],ylim=(0,.043),ylabel='Mean regret (log units)',xlabel='Target / reference unit price')
    legend(a,loc='lower right')
    title(b,'b   Using identical purchases')
    z=csv('geometry/out/history.csv').groupby('cap').mean(numeric_only=True)
    for k,n,c in [('complete','Complete groups only',muted),('partial','Include partial results',teal)]:
        b.plot(z.index,z[k],color=c,label=n,marker='o',ms=4)
    b.fill_between(z.index,z.complete,z.partial,color=teal,alpha=.17)
    b.set(xticks=z.index,ylim=(0,.03),ylabel='Mean regret (log units)',xlabel='Maximum reads per team')
    legend(b,loc='upper right')
    finish(f,'purchases')
def stress():
    f,(a,b)=axes2(gap=.45)
    title(a,'a   Both readings can change')
    d=csv('robust/results/bounds.csv');d=d[(d.study=='history')&(d.cap=='all')&(d.r<=.05)]
    a.axhline(0,color=ink,lw=.9)
    for k,n,c in [('closed_point','Switch on any gain',coral),('closed_gate','Require gap > 4r',teal)]:
        a.plot(d.r,d[k]*1000,color=c,marker='o',ms=4.2,label=n)
    a.set(ylim=(-1.5,1.63),xticks=[0,.01,.025,.04,.05],xticklabels=['0','.01','.025','.04','.05'],xlabel='Radius r (log units)',ylabel='Worst extra gain (× 10⁻³)')
    legend(a,loc='lower left')
    title(b,'b   Only the evaluation changes')
    t=csv('geometry/out/price.csv')
    for m,c in [(16,coral),(26,blue),(39,teal)]:
        z=t[(t['mode']=='V')&(t['items']==m)&(t.repeat_radius<=.05)]
        b.plot(z.repeat_radius,z.omission,color=c,label=f'{m} reads',marker='o',ms=3.6)
    b.axhline(.02,color=ink,lw=.9,ls='--')
    b.set(ylim=(0,.05),xticks=[0,.01,.025,.04,.05],xticklabels=['0','.01','.025','.04','.05'],xlabel='Radius r (log units)',ylabel='Worst seven-team mean regret')
    legend(b,loc='upper left')
    finish(f,'stress')
def transport():
    x=csv('transfer/results/summary.csv');u=csv('transfer/results/pooled.csv')
    v=csv('transfer/results/pooled_paired.csv')
    y=csv('retention/out/scores.csv',dtype={'src':str});w=csv('retention/out/paired.csv',dtype={'src':str})
    f,(a,b)=plt.subplots(1,2,figsize=(7.55,3.02),gridspec_kw={'width_ratios':[1.18,1]})
    f.subplots_adjust(wspace=.18)
    title(a,'a   Regret relative to the initial choice')
    title(b,'b   Flexible minus whole')
    pos=[6,5,4,2.8,1.8,.8]
    for ax in a,b:
        ax.axhline(3.4,color=grid,lw=1);ax.set_ylim(.21,6.55);ax.grid(axis='x',color=grid,lw=.7)
        ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0)
    for i,(k,h) in enumerate(zip(['A_P','esol','lipo','0390','0391','0186'],pos)):
        if i<3:
            z=x[x.test==k].set_index('policy').loss
            q=u[(u.test==k)&(u.seed==0)].set_index('plan').loss
            p=z.prior;measures=[z.pair,q.whole_mc,q.hybrid]
            lo,hi=v[(v.test==k)&(v.minus=='whole_mc')].iloc[0][['linked_q025','linked_q975']]
        else:
            z=y[y.src==k].set_index('method').loss
            p=z.prior;measures=[z.pair,z.whole,z.flex]
            lo,hi=w[(w.src==k)&(w.comparator=='whole')].iloc[0][['linked025','linked975']]
        for j,(m,c,n,s) in enumerate(zip(measures,[blue,coral,teal],['Pair','Whole','Flexible'],['^','s','o'])):
            a.scatter(m/p,h+.165*(1-j),s=28,color=c,marker=s,label=n if i==0 else None,zorder=4)
        diff=(measures[2]-measures[1])/p
        c=teal if diff<0 else coral
        b.plot([lo/p,hi/p],[h,h],color=c,lw=1.55)
        b.scatter(diff,h,s=30,zorder=4,color=c)
    b.axvline(0,color=ink,lw=.95)
    a.set(yticks=pos,yticklabels=['Melting point','Solubility','Log D','NIH','MCE','METLIN'],xlim=(.08,.61),xlabel='Fraction of initial regret')
    a.legend(frameon=False,ncol=3,loc='upper left',bbox_to_anchor=(-.1,-.27),columnspacing=.74,handletextpad=.16)
    b.set(yticks=[],xlim=(-.47,.61),xticks=[-.4,-.2,0,.2,.4,.6],xlabel='Difference / initial regret')
    b.text(.49,-.365,'Lower favors flexible allocation',transform=b.transAxes,ha='center',color=muted,fontsize=8.2)
    finish(f,'transport')
if __name__=='__main__':
    chemistry();design();purchases();stress();transport()
