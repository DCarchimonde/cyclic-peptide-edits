import fitz,itertools,csv
from decimal import Decimal
from pathlib import Path
D=Path.cwd()
def csvrows(file):
 with open(file) as f:return list(csv.DictReader(f))
def canvas(i):
 d=fitz.open('plates/Fig%s.pdf'%{3:8,6:'S4'}[i])
 p=d[0]
 w=[((x+xx)/2,(y+yy)/2,s.replace('−','-').replace(',','')) for x,y,xx,yy,s,*_ in p.get_text('words')]
 assert not len(p.get_images())
 spans=[s for b in p.get_text('dict')['blocks'] for l in b['lines'] for s in l['spans'] if s['text'].strip()]
 assert all(p.rect.contains(fitz.Rect(s['bbox'])) for s in spans)
 print('Figure',{3:8,6:'S4'}[i],'paths',len(p.get_drawings()),'raster images',len(p.get_images()))
 overlap=[]
 for s,t in itertools.combinations(spans,2):
  a,b=map(fitz.Rect,[s['bbox'],t['bbox']])
  c=a&b
  if c.width>1 and c.height>2:overlap.append((s['text'],t['text'],round(c.width,2),round(c.height,2)))
 print('Potential text collisions',overlap)
 return w
w=canvas(3)
src=csvrows('data/f3/groups.csv')
tasks=['site','logp','tb','tm','ri','syr']
checks=0
for j,t in enumerate(tasks+['all']):
 rows=[r for r in src if (r['task']==t or t=='all')]
 m=[0]*8
 for r in rows:
  fr,to=int(r['int_reads']),int(r['for_reads'])
  if fr==to: continue
  if to<fr:
   assert to==0
   m[{2:0,3:1}[fr]]+=fr
  elif fr==0: m[-1]+=to
  else:
   delta=to-fr
   ix=next(i for i,v in enumerate([1,2,4,8,20]) if v>=delta)
   m[2+ix]+=delta
 assert sum(m[:2])==sum(m[2:])
 y0=202+j*15.8 if t!='all' else 302
 values=[int(s) for x,y,s in sorted(w) if abs(y-y0)<2 and x>110]
 assert values==[sum(m[:2])]+m,(j,values,m)
 checks+=len(values)
 print(t,values)
print('Fig8d verified',checks)
w=canvas(6)
src=csvrows('data/f6/pkis2_regret.csv')
checks=0
net=[]
for ix,k in enumerate([2,4,8,16]):
 m=[0]*4;gp=Decimal(0);lp=Decimal(0)
 for r in src:
  a,b=Decimal(r['gauss_'+str(k)]),Decimal(r['static741_'+str(k)])
  if a==b:m[0 if a==0 else 1]+=1
  elif a<b:m[2]+=1; gp+=b-a
  else:m[3]+=1; lp+=a-b
 assert sum(m)==406
 net.append((gp,lp))
 y0=206.5+ix*27
 shown=[int(s) for x,y,s in sorted(w) if 28<x<300 and abs(y-y0)<3]
 assert shown==sorted(m[:2])+sorted(m[2:])
 gross=[s for x,y,s in sorted(w,key=lambda z:z[1]) if 300<x<470 and abs(y-y0)<6]
 assert gross==[f'{v/406:.3f}' for v in [gp,lp]]
 netrow=[s for x,y,s in w if x>470 and abs(y-y0)<3]
 assert netrow==[f'{(lp-gp)/406:.3f}']
 print(k,m,gross,netrow)
 checks+=len(shown)+len(gross)+len(netrow)
assert net[2][1]-net[3][1]==Decimal(229)
assert net[3][0]-net[2][0]==Decimal(86)
print('FigS4d-e verified',checks)
