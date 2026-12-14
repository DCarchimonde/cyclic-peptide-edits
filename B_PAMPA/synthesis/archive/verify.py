"""Verify the historical summary tables and rebuild the double-edit extension."""
from pathlib import Path
import csv, json, subprocess, sys
from statistics import mean
from collections import Counter
HERE=Path(__file__).resolve().parent
BASE=HERE.parents[1]
R=BASE/'results'
if not __debug__:
    raise RuntimeError("Validation requires assertions. Disable optimization.")
def table(file,**where):
    with (R/file).open(encoding="utf-8-sig",newline="") as f:
        return [row for row in csv.DictReader(f) if all(row[k]==str(v) for k,v in where.items())]
def get(file,**where):
    row,=table(file,**where)
    return row
def doc(file):
    return json.loads((R/file).read_text(encoding='utf8'))
def near(obs,ref,tol=.00000051):
    assert abs(float(obs)-float(ref))<=tol,(obs,ref)
def raw():
    d=doc('pairs/summary.json')
    assert d['raw_PAMPA_rows']==6941
    edges=table('pairs/edits.csv')
    assert (len(edges),sum(bool(r['parent_y']) for r in edges))==(4322,3410)
    assert sum(k>1 for k in Counter(r['group_id'] for r in edges).values())==1112
    ids={r['pair_id'] for r in table('model/predictions.csv',model='explicit_edit')}
    assert len(ids)==4272 and {r['split'] for r in edges if r['pair_id'] not in ids}=={'train'}
    groups=Counter(r['group_id'] for r in edges if r['pair_id'] in ids)
    assert sum(k>1 for k in groups.values())==1103
    for src,counts in [('2020_Townsend',(636,1357,551,305,36,1195)),('2021_Kelly',(458,979,399,185,19,773))]:
        g=[r for r in edges if r['pair_id'] in ids and r['source']==src and groups[r['group_id']]>1]
        def count(k):return len({r[k] for r in g})
        assert (count('group_id'),len(g),sum(groups[r['group_id']]==2 for r in g)//2,
                count('backbone_id'),count('protocol_id'),count('variant_id'))==counts
    fixed=table('references/comparison_by_group.csv',cohort='full_common_test')
    loso=table('references_series/comparison_per_parent.csv')
    for method,a,b in [('train_median_delta',.239254,.217724),('explicit_edit',.251065,.214506),
                       ('chem_site',.242826,.186092),('extratrees_abs_diff',.207141,.226319),
                       ('CycDelta_matched_refit',.266043,.193110),('ncAA_RepDistill_matched_readout',.152652,.222529)]:
        for rows,n,reference in [(fixed,460,a),(loso,1103,b)]:
            vals=[float(r['regret']) for r in rows if r['model']==method]
            assert len(vals)==n
            near(mean(vals),reference)
    assert get('references/overlap_by_split.csv',external_pool='cycdelta_train_any',split='test')['either_seen']=='1467'
    exposure=table('references_series/ncaa/phase2_exposure_by_series.csv')
    assert sum(int(r['either_endpoint_seen']) for r in exposure)==3709
    assert sum(int(r['fully_unseen_rank_groups']) for r in exposure)==56
    for m,v in zip(['2D','2D_water','2D_water_hexane'],[.232847,.229699,.234028]):
        r=get('conformation/metrics.csv',evaluation='fixed_test',method=m)
        near(r['parent_equal_regret'],v)
        assert r['rankable_complete_groups']=='216'
    example={r['variant_record_ids'].split(':')[-1]:r['variant_y'] for r in edges if r['protocol_id']=='2020_Townsend:hepta:dP:Pr_Gly:dP'}
    for index,value in [(5094,-5.85),(5098,-5.73),(5099,-5.34),(5113,-5.90),(5114,-5.16),(5118,-5.72)]:
        near(example[str(index)],value)
    print('Edits, split counts, parent averages, exposure, conformation and worked example verified.')

def development():
    for target,swap,dev,held in [
        ('2020_Townsend',(.142070,.150415,.139063),(.128483,.141146,.144368),(.130434,.130285,.155403)),
        ('2021_Kelly',(.205091,.224182,.207146),(.171089,.209559,.203343),(.165615,.208910,.202952))]:
        rows=table('transfer_review/swap_effects.csv',target=target)
        for r in rows:
            near(r['own_regret'],swap[0])
            if r['control'] in ('swapped','d_opt'):near(r['control_regret'],swap[1 if r['control']=='swapped' else 2])
        for method,d,h in zip(('leading_exchange','greedy','exchange'),dev,held):
            for f,m in [('reliability_design/leading',d),('protocol_generalization',h)]:
                pos=[float(r['regret']) for r in table(f+'/means.csv',target=target,method=method)
                     if r['cost']!='0' and r.get('kernel','original')=='original']
                assert len(pos)==8
                near(mean(pos),m)
        for item in table('protocol_generalization/comparisons.csv',target=target,primary=True):
            assert item['pass_rule']==str(target=='2021_Kelly')
    effects=[r for r in table('structure_strata/effects.csv',scope='all',method='leading_exchange')
             if r['control'] in ('exchange','greedy') and int(r['cost'])>0]
    assert len(effects)==sum(float(r['delta_regret'])<0 for r in effects)==32
    assert sum(float(r['protocol_hi'])<0 for r in effects)==31
    assert sum(int(r['subsets']) for r in table('multicentre/reviewed/optimality.csv'))==323299
    print('Development, swap, budget-specific and subset checks passed.')

def source():
    pre='closure/source_audit/results/'
    for pool,sc,n,expected in [('archive','CSV',23,(.080625,.107943,.108099,.107474,.106224,.039355,.047313)),
                               ('drop_mixed','remove_14_18',21,(.079497,.102630,.102630,.102630,.101536,.037203,.044449)),
                               ('drop_Ly','remove_Ly',20,(.085671,.111992,.111992,.111992,.111419,.042408,.053444))]:
        assert get(pre+'population.csv',pool=pool)['menus']==str(n)
        methods=['leading','greedy','exchange','D_nested','D_fixed','kernel_counts','NH_plus_agreement']
        for pol,e in zip(methods,expected):
            if pol in methods[:5]:
                data=table(pre+'teams.csv',pool=pool,scenario=sc,policy=pol)
            else:
                data=table(pre+'priors_by_team.csv',pool=pool,center='CSV',forecast=pol)
            assert len(data)==8
            near(mean(float(r['regret']) for r in data),e)
    calendar=table('frontier/transfer/primary.csv',experiment='calendar',policy='leading',view='fingerprint')
    for rule,expect in [('hard',[.30140625,.274375,.2253125]),('uniform',[.223125,.19625,.19625])]:
        values=sorted((int(r['cutoff']),float(r['regret'])) for r in calendar if r['rule']==rule)
        assert [d for d,x in values]==[2020,2021,2023]
        for (_,obs),ref in zip(values,expect):near(obs,ref)
    orth=doc('frontier/orthogonal/checks.json')
    assert orth['lp_checks']==480 and orth['geometries']==48
    assert doc('frontier/cap/checks.json')['orthants']==54272
    bounds=doc('frontier/geometry/uniform_geometry.json')['bounds']
    for arm,v in [('calendar',.006174425),('external',.077307969)]:
        near(next(r['joint_max'] for r in bounds if r['arm']==arm and r['ridge']==0),v)
    thorpe=[r for r in table('frontier/calibration/ceiling.csv',arm='calendar',ridge=0) if r['impossible']=='True']
    assert len(thorpe)==9 and len(set(r['menu'] for r in thorpe))==3
    near(max(float(r['retained_energy_max']) for r in thorpe),.000358394793)
    assert all(float(r['retained_energy_max'])<float(r['energy_required']) for r in thorpe)
    print('Team-averaged source comparisons, geometry and threshold checks passed.')

def transfer():
    for scope,expected in [('local',(.099944,.098555,.096333)),('pooled',(.036864,.036864,.099944))]:
        for pol,v in zip(['safe','exposure','complete'],expected):
            r=get('value/formula/results/quarter.csv',prior='kernel',ordering='forward',scope=scope,policy=pol,radius=0)
            near(r['regret'],v)
    for pol,v in zip(['gaussian','smallest_margin','prior','coverage','exposure'],[.07376,.07672,.14876,.10656,.10624]):
        near(get('value/freesolv/supplement.csv',comparator=pol,radius='zero')['regret'],v)
    print('Isomer and FreeSolv summary rows verified.')

if __name__=='__main__':
    raw()
    development()
    source()
    transfer()
    subprocess.run([sys.executable,'-B',str(HERE/'double.py')],check=True,stdout=subprocess.DEVNULL)
    print('Double-edit reconstruction, pair checks, sensitivity rows and cluster resampling verified.')
