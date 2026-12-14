"""B116. Sequential comparison design using a directional surrogate for query value."""
from hashlib import sha256
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from scipy.special import erf
from threadpoolctl import threadpool_limits
import design_benchmark as be
import query_design as qd
import support_design as base


PRIMARY={}
SETTINGS={}

PRIMARY['a']='robust_step'
# Acquisition surrogate, observation transform, geometry reward, initial purchases
SETTINGS['a']={
    PRIMARY['a']: ('mixed','sign',1.,'none'),
    'robust_free': ('mixed','sign',0.,'none'),
    'robust_weak': ('mixed','sign',.25,'none'),
    'robust_orig': ('original','sign',1.,'none'),
    'robust_state': ('state','sign',1.,'none'),
    'gaussian': ('original','raw',1.,'none'),
    'robust_guard': ('mixed','sign',1.,'exchange'),
    'robust_greedy': ('mixed','sign',1.,'greedy'),
}

PRIMARY['b']='repair'
# Surrogate, signed correction criterion, eligible candidates, teacher prefix
SETTINGS['b']={
    PRIMARY['b']: ('mixed','project','exchange','all'),
    'anchor': ('mixed','project','exchange','first'),
    'guard': ('mixed','guard','exchange','all'),
    'uncertain': ('mixed','expected','exchange','all'),
    'prior': ('mixed','project','bonus','all'),
    'residual': ('mixed','project','free','all'),
    'correct': ('mixed','guard','bonus','all'),
    'move': ('mixed','expected','bonus','all'),
    'volume': ('mixed','var','exchange','all'),
    'reverse': ('mixed','reverse','exchange','all'),
    'state': ('state','project','exchange','all'),
    'kernel': ('original','project','exchange','all'),
}

PRIMARY['c']='residual_mean'
# Surrogate, transfer correction, bonus weight, teacher conditioning
SETTINGS['c']={
    PRIMARY['c']: ('mixed','mean',0.,'all'),
    'direction': ('mixed','project',0.,'first'),
    'anchor_raw': ('mixed','mean',0.,'first'),
    'evidence': ('mixed','confidence',0.,'all'),
    'amplitude': ('mixed','absolute',0.,'all'),
    'state_only': ('state','project',0.,'all'),
    'residual_scale': ('mixed','project',.1,'all'),
    'adaptive_scale': ('mixed','dynamic',0.,'all'),
    'correct_var': ('mixed','var',0.,'all'),
    'adaptive_bias': ('mixed','dynamic',.1,'all'),
    'state_first': ('state','project',0.,'first'),
    'directional': ('mixed','direction',0.,'all'),
    'gradient': ('mixed','gradient',0.,'all'),
}

PRIMARY['d']='anchor_scale'
# Teacher geometry for queries, for references, scale and margin transform
SETTINGS['d']={
    PRIMARY['d']: ('state','state','anchor',1.),
    'mix_scale': ('mixed','mixed','anchor',1.),
    'mixed_state': ('mixed','state','common',1.),
    'state_mixed': ('state','mixed','common',1.),
    'state_original': ('state','original','common',1.),
    'soft_state': ('state','state','range',1.),
    'soft_mix': ('mixed','mixed','range',1.),
    'agnostic': ('state','state','signed',1.),
    'square_state': ('state','state','common',2.),
    'root_state': ('state','state','common',.5),
    'all_state': ('state','state','common',0.),
    'state_clip': ('state','state','clip',1.),
    'diff': ('diff','state','common',1.),
    'spread_state': ('state','state','anchor_range',1.),
}

PRIMARY['e']='confidence'
# Geometry interpolation weight on ring state, innovation sign, risk control, sample scale
SETTINGS['e']={
    PRIMARY['e']: (1.,'consensus','symmetric','range'),
    'stiff': (1.,'state','plain','range'),
    'blend': (.75,'state','plain','range'),
    'equal': (.5,'state','plain','range'),
    'blend_conf': (.75,'consensus','symmetric','range'),
    'equal_conf': (.5,'consensus','symmetric','range'),
    'sign_safe': (1.,'state','symmetric','range'),
    'fidelity': (1.,'query','plain','range'),
    'fidelity_mix': (.5,'query','plain','range'),
    'redundant': (1.,'state','preserve','range'),
    'stiff_anchor': (1.,'state','plain','anchor'),
    'blend_anchor': (.75,'state','plain','anchor'),
    'equal_anchor': (.5,'state','plain','anchor'),
    'weak': (1.,'state','plain','weak'),
    'strong': (1.,'state','plain','strong'),
    'weak_mix': (.5,'state','plain','weak'),
    'strong_mix': (.5,'state','plain','strong'),
}

PRIMARY['f']='coherent'
# Anchor criterion and scope, structural teacher mixture, measurement-scale proxy
SETTINGS['f']={
    PRIMARY['f']: ('coherent','near',.75,'anchor'),
    'opportunity': ('opportunity','near',.75,'anchor'),
    'coverage': ('coverage','near',.75,'anchor'),
    'coherent_tie': ('coherent','tie',.75,'anchor'),
    'opportunity_tie': ('opportunity','tie',.75,'anchor'),
    'coverage_tie': ('coverage','tie',.75,'anchor'),
    'replicate': ('agreement','tie',.75,'anchor'),
    'agreement': ('agreement','near',.75,'anchor'),
    'raw': ('raw','full',.75,'anchor'),
    'balanced': ('coherent','soft',.75,'anchor'),
    'coherent_first': ('coherent','pair',.75,'anchor'),
    'balanced_first': ('agreement','pair',.75,'anchor'),
    'coverage_first': ('coverage','pair',.75,'anchor'),
    'weak_state': ('coherent','near',1.,'anchor'),
    'weak_mixed': ('coherent','near',.5,'anchor'),
}

PRIMARY['g']='preserve'
SETTINGS['g']={
    PRIMARY['g']: ('restricted',2,.75,'anchor'),
    'anchor_only': ('restricted',1,.75,'anchor'),
    'four': ('restricted',4,.75,'anchor'),
    'state': ('restricted',2,1.,'anchor'),
    'free': ('free',2,.75,'anchor'),
    'single': ('free',1,.75,'anchor'),
    'multi': ('free',4,.75,'anchor'),
    'indifferent': ('restricted',2,.75,'absolute'),
    'indifferent_free': ('free',2,.75,'absolute'),
    'mixed': ('restricted',2,.5,'anchor'),
    'b118': ('restricted',8,.75,'anchor'),
}
SCALE=.5


def geometry(k,left,u,v):
    r=qd.contrast_kernel(k,left,left+1,left,left+1)+base.RIDGE*np.eye(len(left))
    c=qd.contrast_kernel(k,u,v,left,left+1)
    return r,c


def condition(view,j,d):
    r,c=view
    if not len(j):
        return np.diag(r),c,np.zeros(len(r)),np.zeros(len(c))
    lin=np.linalg.solve(r[np.ix_(j,j)],r[j])
    var=np.diag(r)-(lin*r[j]).sum(axis=0)
    var[j]=1.
    if np.any(var<=0):raise ArithmeticError('Nonpositive variance')
    coeff=np.linalg.solve(r[np.ix_(j,j)],d)
    return var,c-c[:,j]@lin,d@lin,c[:,j]@coeff


def utility(raw,teacher):
    """E[T sign(S)] when T and the next observation have a joint Gaussian law.

    T is a query difference, S the original linear predictor after purchase.
    Under the surrogate D ~ N(a,v), cov(T,D)=h and E[T]=m. With the
    current raw forecast s, raw reference estimate p, and gain b, the
    updated forecast is s + b*(D - p). The common scale cancels.
    """
    r,c,p,s=raw
    v,h,a,m=teacher
    b=c/r
    std=np.sqrt(v)
    mu=s[:,None]+b*(a-p)
    sd=np.abs(b)*std
    z=np.divide(mu,sd,out=np.sign(mu)*40.,where=sd>1.e-14)
    return m[:,None]*erf(z/np.sqrt(2.)) + np.sqrt(2./np.pi)*np.exp(-.5*z*z)*np.sign(b)*(h/std)


def select_a(views,w,bb,anchors,read,view,transform,bonus,pilot):
    paid=[]
    obs=[]
    ok=np.ones(len(bb),bool)
    for k in range(8):
        j=np.asarray(paid,int)
        d=np.array(obs)/SCALE
        if k<2 and pilot!='none':
            idx=int(anchors[pilot][k])
        else:
            raw=condition(views['original'],j,d)
            teacher=condition(views[view],j,np.sign(d) if transform=='sign' else d)
            gain=w@utility(raw,teacher)+bonus*np.log(raw[0])
            idx=int(np.argmax(np.where(ok,gain,-np.inf)))
        if not ok[idx]:raise ValueError('Ineligible purchase')
        ok[bb==bb[idx]]=False
        paid.append(idx)
        obs.append(read(idx))
    return np.asarray(paid)


def select_b(views,w,bb,anchors,read,view,transform,bonus,pilot):
    paid=[]
    obs=[]
    ok=np.ones(len(bb),bool)
    anchor=anchors['exchange']
    if bonus=='exchange':
        ok[:]=False
        ok[anchor]=True
    for k in range(8):
        j=np.asarray(paid,int)
        d=np.array(obs)/SCALE
        if k==0:
            idx=int(anchor[0])
        else:
            raw=condition(views['original'],j,d)
            teacher=condition(views[view],j,np.sign(d))
            if pilot=='first':
                teacher=condition(views[view],j[:1],np.sign(d[:1]))
            r,c,p,s=raw
            v,h,a,m=teacher
            b=c/r
            # Predict in the directional teacher, then repair discrepancy to raw forecast.
            goal=np.sign(a)
            proxy=s[:,None]+b*(goal-p)
            if transform=='project':gain=w@(np.sign(proxy)*m[:,None])
            if transform=='guard':gain=-w@((proxy-m[:,None])**2)
            if transform=='expected':gain=w@utility(raw,teacher)
            if transform=='var':gain=r.copy()
            if transform=='reverse':gain=-r.copy()
            if bonus=='bonus':gain+=np.log(r)
            idx=int(np.argmax(np.where(ok,gain,-np.inf)))
        if not ok[idx]:raise ValueError('Ineligible purchase')
        ok[bb==bb[idx]]=False
        paid.append(idx)
        obs.append(read(idx))
    return np.asarray(paid)


def select_c(views,w,bb,anchors,read,view,transform,bonus,pilot):
    paid=[]
    obs=[]
    ok=np.ones(len(bb),bool)
    anchor=anchors['exchange']
    for k in range(8):
        j=np.asarray(paid,int)
        d=np.array(obs)/SCALE
        if k==0:
            idx=int(anchor[0])
        else:
            raw=condition(views['original'],j,d)
            teacher=condition(views[view],j,np.sign(d))
            if pilot=='first':
                teacher=condition(views[view],j[:1],np.sign(d[:1]))
            r,c,p,s=raw
            v,h,a,m=teacher
            b=c/r
            # Predict in the directional teacher, then repair discrepancy to raw forecast.
            goal=np.sign(a)
            if transform=='dynamic':goal*=np.mean(np.abs(d))
            if transform=='mean':goal=a
            if transform=='absolute':goal=a/(np.mean(np.abs(a))+1.e-8)
            proxy=s[:,None]+b*(goal-p)
            align=np.sign(proxy)*m[:,None]
            if transform=='confidence':
                frac=np.abs(a)/(np.sqrt(v)+np.abs(a))
                other=s[:,None]+b*(-goal-p)
                align=(align*(1+frac)+np.sign(other)*m[:,None]*(1-frac))*.5
            if transform=='var':align=proxy*m[:,None]
            if transform=='direction':align=np.sign(proxy)*np.sign(m[:,None])
            if transform=='gradient':align=proxy*(m-s)[:,None]-.5*(proxy-s[:,None])**2
            gain=w@align+bonus*np.log(r)
            idx=int(np.argmax(np.where(ok,gain,-np.inf)))
        if not ok[idx]:raise ValueError('Ineligible purchase')
        ok[bb==bb[idx]]=False
        paid.append(idx)
        obs.append(read(idx))
    return np.asarray(paid)


def select_d(views,w,bb,anchors,read,view,ref,scale,power):
    paid=[]
    obs=[]
    ok=np.ones(len(bb),bool)
    anchor=anchors['exchange'][0]
    a=views[ref][0][:,anchor]
    m=views[view][1][:,anchor]
    m=np.sign(m)*np.abs(m)**power
    for k in range(8):
        j=np.asarray(paid,int)
        d=np.array(obs)/SCALE
        if k==0:
            idx=int(anchor)
        else:
            r,c,p,s=condition(views['original'],j,d)
            # Orient to the first choice as positive.
            b=c/r
            y0=np.sign(d[0]) or 1.
            s=s*y0
            p=p*y0
            goal=np.sign(a)
            if scale.startswith('anchor'):goal=goal*abs(d[0])
            if scale=='clip':goal=goal*np.clip(abs(d[0]),.5,2.)
            amp={'range':(.5,1.,2.),'anchor_range':(.5,1.,2.),'signed':(-1.,1.)}.get(scale,(1.,))
            gain=np.zeros(len(bb))
            for z in amp:
                proxy=s[:,None]+b*(z*goal-p)
                gain+=(w*m)@np.sign(proxy)
            idx=int(np.argmax(np.where(ok,gain,-np.inf)))
        if not ok[idx]:raise ValueError('Ineligible purchase')
        ok[bb==bb[idx]]=False
        paid.append(idx)
        obs.append(read(idx))
    return np.asarray(paid)


def sign(v):
    return np.where(abs(v)>1.e-10,np.sign(v),0.)



def choose_anchor(views,w,anchors,criterion,scope):
    r,c=views['original']
    _,q=views['state']
    score=np.diag(r)
    coverage=w@np.abs(q)
    coherent=w@(q*sign(c))
    index={'coherent':coherent,'opportunity':coverage-coherent,'coverage':coverage,'raw':score,
           'agreement':coherent/np.maximum(coverage,1.e-8)}[criterion]
    if scope=='tie':index=np.where(score>score.max()-1.e-8,index,-np.inf)
    if scope=='near':index=np.where(score>=.99*score.max(),index,-np.inf)
    if scope=='soft':index=index+np.log(score)
    if scope=='pair':index=np.where(np.isin(np.arange(len(score)),anchors['exchange'][:2]),index,-np.inf)
    return int(np.argmax(index))


def select_anchor(views,w,bb,anchors,read,phase,config):
    paid=[]
    obs=[]
    ok=np.ones(len(bb),bool)
    ref,mode='state','plain'
    if phase=='e':
        weight,ref,mode,scale=config
        seed=anchors['exchange'][:1]
    elif phase=='f':
        criterion,scope,weight,scale=config
        seed=[choose_anchor(views,w,anchors,criterion,scope)]
    elif phase=='g':
        scope,prefix,weight,scale=config
        seed=anchors['supported'][:prefix]
        if scope=='restricted':
            ok[:]=False
            ok[anchors['supported']]=True
    else:raise ValueError('Unknown phase')
    anchor=seed[0]
    a=views['state'][0][:,anchor]
    m=weight*views['state'][1][:,anchor]+(1-weight)*views['original'][1][:,anchor]
    alt=views['original'][0][:,anchor]
    goal=sign(a)
    if ref=='consensus':goal=(sign(a)+sign(alt))/2
    if ref=='query':goal=sign((w*m)@views['original'][1])
    if mode=='symmetric':prob=.5+.5*np.minimum(1.,abs(a)/(np.mean(abs(a))+1.e-8))
    amp={'range':(.5,1.,2.),'weak':(.125,.25,.5),'strong':(1.,2.,4.),'anchor':(.5,1.,2.),'absolute':(.5,1.,2.)}[scale]
    for k in range(8):
        j=np.asarray(paid,int)
        d=np.array(obs)/SCALE
        if k<len(seed):
            idx=int(seed[k])
        else:
            r,c,p,s=condition(views['original'],j,d)
            b=c/r
            y0=np.sign(d[0]) or 1.
            s=s*y0
            p=p*y0
            factor=abs(d[0]) if scale=='anchor' else 1.
            gain=np.zeros(len(bb))
            for z in amp:
                proxy=s[:,None]+b*(z*factor*goal-p)
                margin=sign(proxy)
                if mode=='symmetric':
                    alt_proxy=s[:,None]+b*(-z*factor*goal-p)
                    margin=margin*prob+sign(alt_proxy)*(1-prob)
                gain+=(w*m)@margin
                if mode=='preserve':gain-=.5*(w*s)@(sign(s[:,None])-margin)
            idx=int(np.argmax(np.where(ok,gain,-np.inf)))
        if not ok[idx]:raise ValueError('Ineligible purchase')
        ok[bb==bb[idx]]=False
        paid.append(idx)
        obs.append(read(idx))
    return np.asarray(paid)


def permitted(left,bb,y,receipts):
    """No response leaves this closure until the corresponding index is bought."""
    used=set()
    def read(idx):
        if not (0<=idx<len(left)) or bb[idx] in used or len(used)>=8:
            raise ValueError('Invalid purchase request')
        used.add(bb[idx])
        a=left[idx]
        receipts.append(idx)
        return float(y[a]-y[a+1])
    return read


def build(t,y,phases):
    menus=t.menus
    starts=menus.left.to_numpy()
    backbones=pd.factorize(menus.backbone_id,sort=True)[0]
    kernels={'original':t.gram,'mixed':t.mix,'state':2*t.mix-t.gram,'diff':t.mix-t.gram}
    if 'g' in phases:
        import repeated_context as rc
        initial=rc.build(t)['supported']
    orders={phase:{k:[] for k in SETTINGS[phase]} for phase in phases}
    for f,(_,test,p) in enumerate(t.layouts):
        if np.any(test[p]) or np.any(menus['size'].to_numpy()[p]!=2) or np.any(np.isin(backbones[p],backbones[test])):
            raise ValueError('Contaminated purchase pool')
        a=starts[p]
        u,v,w=qd.query_contrasts(menus,test)
        views={k:geometry(g,a,u,v) for k,g in kernels.items()}
        bb=backbones[p]
        anchors={k:np.searchsorted(p,order[f]) for k,order in t.anchors.items()}
        for k,z in anchors.items():np.testing.assert_array_equal(p[z],t.anchors[k][f])
        if 'g' in phases:
            anchors['supported']=np.searchsorted(p,initial[f])
            np.testing.assert_array_equal(p[anchors['supported']],initial[f])
        for phase in phases:
            for method,config in SETTINGS[phase].items():
                receipts=[]
                args=views,w,bb,anchors,permitted(a,bb,y,receipts)
                if phase in 'abcd':
                    choice={'a':select_a,'b':select_b,'c':select_c,'d':select_d}[phase](*args,*config)
                else:
                    choice=select_anchor(*args,phase,config)
                np.testing.assert_array_equal(choice,receipts)
                if phase=='g' and config[0]=='restricted':
                    np.testing.assert_array_equal(np.sort(choice),np.sort(anchors['supported']))
                orders[phase][method].append(p[choice])
        if (f+1)%10==0:print(t.name, f+1,flush=True)
    return {phase:{k:np.stack(z) for k,z in group.items()} for phase,group in orders.items()}


def paired_increment(t,plans,truth):
    """Within the same final panel, compare all prefix orders with B118."""
    names=[k for k in SETTINGS['g'] if SETTINGS['g'][k][0]=='restricted']
    a=be.score(t,{k:plans[k] for k in names},truth)[:,:,0]
    delta=a-a[:,names.index('b118'):names.index('b118')+1]
    if np.max(abs(delta[:,:,-1]))>1.e-9:
        raise ArithmeticError('Reordering changed the final readout')
    code,n,draws=be.dc.weights(t.menus.protocol_id,t.idx,0)
    for i,method in enumerate(names):
        if method=='b118':continue
        for b,cost in enumerate((*be.dc.GRID,0)):
            diff=delta[:,i,b,0] if cost else delta[:,i,:,0].mean(axis=1)
            agg=np.bincount(code,weights=diff)
            lo,hi=np.quantile((draws@agg)/(draws@n),[.025,.975])
            yield dict(target=t.name,method=method,cost=cost,delta_regret=diff.mean(),
                       protocol_lo=lo,protocol_hi=hi,equal_protocol=np.mean(agg/n))


def run(out,phases):
    out.mkdir(exist_ok=True,parents=True)
    if any(out.iterdir()) or not phases or len(set(phases))!=len(phases):
        raise ValueError('Supply a fresh output directory and distinct phase letters')
    if be.cr.DRAWS!=5000 or base.RIDGE!=.25 or tuple(be.dc.GRID)!=tuple(range(2,17,2)):
        raise ValueError('Changed benchmark')
    modules=[Path(__file__),Path(be.__file__)]
    if 'g' in phases:
        modules.extend(Path(__file__).with_name(n+'.py') for n in ('repeated_context','matched_context','geometric_design'))
    be.save(out/'plan.json',dict(phase_leads={k:PRIMARY[k] for k in phases},
        history='B116 exploratory development on the same two historical studies, in order a through g. Phase g follows B118.',
        settings={k:SETTINGS[k] for k in phases},scale=SCALE,costs=list(be.dc.GRID),
        draws=be.cr.DRAWS,seed=be.dc.SEED,code_lf={p.name:be.digest(p) for p in modules},archive=base.ARCHIVE,
        rule='Require all four original-kernel comparisons to pass the B113 rule.'))
    work,truth=be.tasks()
    frozen=[]
    schedules={k:{} for k in phases}
    for i,(t,ids) in enumerate(work):
        group=build(t,truth[i],phases)
        frozen.append({})
        for k in phases:
            plans=be.check(t,ids,group[k])
            schedules[k][t.name]={m:sha256(x.astype('<i4').tobytes()).hexdigest() for m,x in plans.items()}
            frozen[i][k]=plans
    be.save(out/'schedules.json',schedules)
    combined={k:[] for k in ('means','comparisons','protocols','replay')}
    for phase in phases:
        records={k:[] for k in combined}
        for i,(t,_) in enumerate(work):
            be.summarise(t,frozen[i][phase],truth[i],PRIMARY[phase],records)
        if len(records['replay'])!=168 or len(records['protocols'])!=110:raise ArithmeticError('Replay coverage')
        for k,rows in records.items():
            combined[k].extend(dict(phase=phase,**row) for row in rows)
    if 'g' in phases:
        combined['within_panel']=[r for i,(t,_) in enumerate(work) for r in paired_increment(t,frozen[i]['g'],truth[i])]
    for k,rows in combined.items():
        pd.DataFrame(rows).to_csv(out/(k+'.csv'),index=False,lineterminator='\n')
    tab=pd.DataFrame(combined['comparisons'])
    a=tab[(tab.kernel=='original') & tab.primary]
    print(a[['phase','target','method','control','delta_regret','protocol_hi','pass_rule']].to_string(index=False),flush=True)
    be.save(out/'status.json',dict(status='OK',phase_lead_passes={k:int(a[a.phase==k].pass_rule.sum()) for k in phases},
            required_per_method=4,replays=len(combined['replay']),methods=sum(len(SETTINGS[k]) for k in phases),
            sha256_lf={p.name:be.digest(p) for p in sorted(out.iterdir())}))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--phases',default='abcdefg',help='A subset of abcdefg, default all')
    args=parser.parse_args()
    with threadpool_limits(limits=1):run(args.out,args.phases)
