"""Independent consistency checks on archived two-read stress tables and toy problems."""
import sys
sys.dont_write_bytecode=True
from itertools import product
from pathlib import Path
import csv
import hashlib
import json
import math
import stress as s

def read(folder,name):
    with (folder/(name+'.csv')).open(encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f))

def signed_example():
    # Measured part of each menu. 'b' is used twice, with opposing roles.
    table={'a':0., 'b':.05, 'c':.1}
    rows=[s.Row(('a','b'),(1.,0.),.5,'A',False),
          s.Row(('b','c'),(1.,0.),.5,'B',False)]
    assert len(list(s.connected(rows)))==1
    # Under exact selection b cancels. Summing two per-menu bounds would be looser.
    lo=s.worst([s.states(table,rows)],0,.025)
    assert abs(lo-.025)<1.e-12
    for radius in (.005,.01,.025,.05):
        for threshold in (0.,4*radius):
            actual=s.branch_min(rows,table,radius,threshold)
            # Enumerate a five-level grid for the first read and all repeat corners.
            # On this toy it attains the continuous optimum, including equality cases.
            smallest=math.inf
            for first in product(range(-2,3),repeat=3):
                z=[base+k*radius/2 for base,k in zip(table.values(),first)]
                for second in product((-1,1),repeat=3):
                    y=[base+k*radius for base,k in zip(table.values(),second)]
                    gain=sum(.5*(y[i+1]-y[i]) for i in (0,1)
                             if z[i+1]-z[i]>threshold+1.e-12)
                    smallest=min(smallest,gain)
            assert abs(smallest-actual)<1e-10

def verify(folder):
    signed_example()
    checks=json.loads((folder/'checks.json').read_text())
    for path,expected in checks['input_sha256_lf'].items():
        data=(s.ROOT/path).read_bytes().replace(b'\r\n',b'\n')
        assert hashlib.sha256(data).hexdigest()==expected
    for name,count in checks['counts'].items():
        assert len(read(folder,name))==count
    thresholds={(d['study'],d['cap']):d for d in read(folder,'frontiers')}
    for key,expected in [(('history','all'),.02339285714),
                         (('Townsend','1/2'),.2408333333),
                         (('Kelly','1/2'),.105)]:
        assert abs(float(thresholds[key]['both'])-expected)<1e-8
    for v in read(folder,'bounds'):
        assert float(v['closed_gate'])>=float(v['guarded_floor'])-1e-10
        if v['study']=='history' and v['cap']=='all' and float(v['r'])==.025:
            assert abs(float(v['closed_point'])+.0000625)<1e-10
            assert abs(float(v['closed_gate'])-.00078125)<1e-10
    for v in read(folder,'paired'):
        assert abs(float(v['gain_complete_over_prior'])+float(v['extra_mean'])
                   -float(v['gain_all_over_prior']))<1e-9
        assert abs(float(v['extra_mean'])-float(v['extra_exact']))<6*float(v['extra_mcse'])+1e-10
    for n,prior,win,fail in [('5','NH',8,0),('5','uniform',14,4),('3','NH',8,2)]:
        sub=[r for r in read(folder,'CP1') if r['n']==n and r['prior']==prior]
        assert sum(int(r['improved']) for r in sub)==win
        assert sum(int(r['worsened']) for r in sub)==fail
    print('PASS: shared-product example, panel counts, inputs, bounds, Gaussian comparisons and CP1.')

if __name__=='__main__':
    verify(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent/'results')
