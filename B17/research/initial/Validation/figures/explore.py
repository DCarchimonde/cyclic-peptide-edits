"""Rebuild the Chinese standalone interactive chart using the verified score tables."""
from pathlib import Path
import csv,json
from collections import defaultdict
base=Path(__file__).resolve().parents[1]
def rows(name):
 with (base/'results'/(name+'.csv')).open(encoding='utf8',newline='') as f:return list(csv.DictReader(f))
curves=rows('curves')
loss=defaultdict(list)
for r in rows('group'):
 if r['policy'] in {'mean','robust','whole','two'}:
  assert float(r['w'])==1
  loss[r['id'],r['policy']].append(float(r['regret']))
intervals=rows('intervals')
payload=[]
for j,label in [('Papp','ExpansionRx · Caco-2 通透性 Papp'),('Efflux','ExpansionRx · Caco-2 外排比'),('KSOL','ExpansionRx · 动力学溶解度'),('HLM','ExpansionRx · 人肝微粒体清除'),('MLM','ExpansionRx · 小鼠肝微粒体清除'),('BioSOL','Biogen · 溶解度'),('BioHLM','Biogen · 人肝微粒体清除'),('BioER','Biogen · MDR1-MDCK 外排比'),('Papp_ET','ExpansionRx · Papp · ExtraTrees 敏感性')]:
 for a,b in [('mean','whole'),('robust','two')]:
  def match(r):return (r['id'],r['A'],r['B'])==(j,a,b)
  pts=[]
  for r in filter(match,curves):
   cut=float(r['cut']);norm=float(r['normalized'])
   vals=[sum(v<=cut+1e-12 for v in loss[j,key]) for key in (a,b)]
   assert abs((vals[0]-vals[1])/int(r['n'])-float(r['diff']))<1e-10
   pts.append([norm,*vals])
  pairs={r['metric']:[float(r[u]) for u in ['estimate','low','high']] for r in filter(match,intervals)}
  n=len(loss[j,a])
  assert len(loss[j,b])==n and len(pairs)==4 and pts[0][0]==0 and pts[-1][1:]==[n,n]
  for key,v in [('hit_difference',0),('coverage_difference',.5)]:
   z=next(t for t in pts if t[0]==v)
   assert abs((z[1]-z[2])/n-pairs[key][0])<1e-10
  sigma=float(next(r['sigma'] for r in rows('group') if r['id']==j))
  mean=[sum(loss[j,key])/n for key in (a,b)]
  area=sum((r[1]-r[2])*(s[0]-r[0]) for r,s in zip(pts,pts[1:]))/n
  assert abs(area*sigma+mean[0]-mean[1])<1e-9
  payload.append(dict(label=label,n=n,s=sigma,mean=mean,points=pts,ci=pairs,unit='log' if j.startswith('Bio') else 'asinh'))
assert len(payload)==18
page=r'''<!DOCTYPE html><html lang="zh-CN"><meta charset=utf-8><meta name="viewport" content="width=device-width, initial-scale=1"><meta http-equiv="Content-Security-Policy" content="default-src 'none';style-src 'unsafe-inline';script-src 'unsafe-inline';connect-src 'none';base-uri 'none'">
<title>容许多大的偏差？｜分子筛选的外部数据检验</title>
<style>
:root{--t:#007a7d;--o:#b54b24;--n:#123653;--g:#516e81;--l:#d2e2e9}*{box-sizing:border-box}body{margin:0;background:#eff6f8;color:var(--n);font:15px/1.62 system-ui,'Microsoft YaHei',sans-serif;font-variant-numeric:tabular-nums}main{margin:auto;max-width:990px;padding:24px}header{display:flex;gap:10px;justify-content:space-between;border-bottom:1px solid #a5c9cf;color:var(--t);font-size:12px;letter-spacing:.09em;padding-bottom:10px}
h1{font:700 34px/1.35 'Noto Serif CJK SC',SimSun,serif;margin:18px 0 5px}h2{font-size:18px;margin:0 0 6px}p{margin:5px 0}section{background:white;border:1px solid var(--l);border-radius:12px;padding:18px 22px;margin:14px 0}label,small,.note,footer{color:var(--g);font-size:13px}button,select{font:inherit;color:var(--n);border-radius:7px;border:1px solid #b8cfd9;background:white;padding:7px;cursor:pointer}select{display:block;width:100%;font-size:14px;margin-top:5px}button:hover,button[aria-pressed=true]{background:var(--n);color:white}button{font-size:13px;padding:6px 10px}.twocol{display:grid;grid-template-columns:1.3fr 1fr;gap:14px;margin:17px 0 9px}.bar{display:flex;flex-wrap:wrap;align-items:center;justify-content:space-between;gap:8px}.nums{display:grid;grid-template-columns:1fr 1fr 1fr;gap:9px;margin:15px 0}.nums>div{padding:12px 14px;border-radius:8px;background:#f0f5fb}.nums>div:first-child{background:#e8f6f3;color:var(--t)}.nums>div:nth-child(2){background:#fff1e9;color:var(--o)}b{font-size:24px;display:block}svg{font-family:inherit;display:block;cursor:crosshair;width:100%;touch-action:pan-y}input{display:block;accent-color:var(--t);width:100%;margin:10px 0}table{font-size:14px;width:100%;border-collapse:collapse;margin:8px 0}th,td{border-bottom:1px solid var(--l);padding:7px 2px;text-align:right}th{font-weight:500;color:var(--g);font-size:13px}td:first-child,th:first-child{text-align:left}tr.on{background:#e6f6f6}#readout{font-weight:700;color:var(--t)}#msg{border-left:3px solid var(--t);padding:8px 11px;background:#f3f8f9;margin:11px 0}
@media(max-width:670px){main{padding:12px}h1{font-size:25px}section{padding:13px}.twocol{grid-template-columns:1fr;gap:6px}.nums{gap:5px}.nums>div{font-size:12px;padding:8px 5px}.nums small{font-size:11px}b{font-size:18px}td,th{font-size:12px}td:last-child{min-width:102px}header{font-size:10px}}
</style>
<main><header><strong>B 线　/　分子筛选</strong><span>外部公开数据　·　离线交互图</span></header>
<h1>允许一点偏差，哪张清单更好？</h1>
<p>先看准确选出组内最佳分子的次数，再把容差调到 0.5 σ。注意两张清单的达标数量如何变化。</p>
<div class="twocol"><label>来源与终点<select id="source"></select></label><label>测量策略<select id="pair"><option>灵活分配　与　整组测量</option><option>稳健分配　与　每组前二</option></select></label></div>
<div class="note" id="meta"></div>
<section><div class="bar"><h2>组内允许的最大损失</h2><div><button id="zero">精确命中</button> <button id="half">0.5 σ</button> <button id="prev" aria-label="上一拐点">←</button> <button id="next" aria-label="下一拐点">→</button></div></div>
<input id="slider" type="range" min="0" max="10000" step="1" value="0" aria-label="容差设定">
<div id="readout"></div><div class="nums" aria-live="polite"><div><span id="namea"></span><b id="sa"></b><small id="ma"></small></div><div><span id="nameb"></span><b id="sb"></b><small id="mb"></small></div><div>A 减 B<b id="delta"></b><small id="rate"></small></div></div>
<div class="bar"><strong>达标组数差</strong><small><span style="color:var(--t)">■ A 更多</span>　<span style="color:var(--o)">■ B 更多</span>　虚线标出当前容差</small></div>
<svg id="chart" role="img" aria-label="组数差随容差变化的阶梯曲线"></svg>
<div class="note">点击曲线选择容差，或用箭头切换相邻拐点。横轴为校准尺度 σ 的倍数。并列最佳也计入命中。两种策略使用同一张结果表选择和评分。</div></section>
<section><h2 id="heading">预先指定的比较</h2><div id="msg"></div>
<table><thead><tr><th>指标</th><th>估计值</th><th>配对 95% 范围</th></tr></thead><tbody id="tab"></tbody></table>
<p class="note">前三项按 A 减 B 计算。平均损失差为负表示 A 损失更小，达标率差为正表示 A 覆盖更多组。最坏优势按 B 的惩罚减去 A 的惩罚计算，正值支持 A。范围来自 10,000 次按骨架组配对重抽样，保持模型和清单固定。只在两个预设容差展示达标率区间。</p>
<details><summary>如何理解最坏优势与校准尺度？</summary>
<p>σ 取自校准组中预测残差差异的尺度估计。每个模型单独校准。标准化损失为原分析尺度的损失除以 σ。对每个组都用同一条惩罚函数，其斜率可在 1 至 3 之间变化，未精确命中时另付 0 至 1 的惩罚。最坏优势指这组函数中对 A 最不利的平均优势。该数值基于完整曲线，调节滑杆不会改变它。</p>
<p>灵活方案可跳过、测量部分或测完整组。整组方案只能跳过或测完。跳过时保留初始首选。稳健方案按预测情景保护相对每组前二的表现。此处八个岭回归任务中，稳健与灵活分配选中了相同清单。不同终点共享部分分子，ExtraTrees 重用 Papp 的 74 组。</p></details></section>
<footer>新来源的回顾性检验　·　数据来自配套分析的 results 文件夹。该页面包含全部交互数据，不调用网络。</footer></main>
<script>
const data=__DATA__,el=s=>document.getElementById(s),put=(s,v)=>el(s).textContent=v;
for(let j=0;j<data.length;j+=2)el('source').add(new Option(data[j].label,j));
const num=(x,p=2)=>(x>0?'+':'')+x.toFixed(p).replace('-','−');
let d,t=0,end,w,L=36,R=18
function choose(){let j=+el('source').value+el('pair').selectedIndex;d=data[j];end=d.points.at(-1)[0];let test=j%2;
put('meta',d.n+' 个骨架组　·　'+(2*d.n)+' 次测量　·　'+(j>=16?'ExtraTrees':'岭回归')+'　·　'+d.unit+' 分析尺度')
put('namea',test?'A　稳健分配':'A　灵活分配');put('nameb',test?'B　每组前二':'B　整组测量')
put('ma','平均损失 '+d.mean[0].toFixed(4));put('mb','平均损失 '+d.mean[1].toFixed(4));
put('heading',j<2?'Papp 主检验 '+(j+1):j>=16?'模型敏感性分析':'次要终点的描述性比较')
put('msg',j===0?'灵活分配的平均损失更小，精确命中更少。两项估计方向均符合预设条件，但两个区间均包含零，未达到预设的区间标准。':j===1?'稳健方案相对每组前二的最坏优势为负，区间包含零。未通过预设的正优势检验。':'以下比较用于观察结果在不同终点或模型上的变化，不能替代两项主检验。')
el('tab').innerHTML=['regret_difference','hit_difference','coverage_difference','advantage'].map((k,i)=>{
 let rate=i===1||i===2,fmt=x=>num(x*(rate?100:1),rate?2:5),[z,a,b]=d.ci[k].map(fmt);
 return '<tr class="'+((j===0&&(i===0||i===1))||(j===1&&i===3)?'on':'')+'"><td>'+['平均损失差（'+d.unit+'）','精确命中率差（百分点）','0.5 σ 达标率差（百分点）','最坏优势（无量纲）'][i]+'</td><td>'+z+'</td><td>['+a+', '+b+']</td></tr>'
}).join('');draw(0)}
function draw(v){t=Math.min(end,Math.max(0,v));const P=d.points,idx=P.findLastIndex(p=>p[0]<=t),[at,a,b]=P[idx],s=a-b;
put('sa',a+' / '+d.n);put('sb',b+' / '+d.n);put('delta',num(s,0)+' 组');put('rate',num(100*s/d.n)+' 个百分点');put('readout','当前容差 '+Number(t.toFixed(5))+' σ　≈　'+(t*d.s).toFixed(5)+' '+d.unit+' 单位');
el('slider').value=Math.round(t/end*10000);el('zero').setAttribute('aria-pressed',t===0);el('half').setAttribute('aria-pressed',t===.5);
let svg=el('chart');w=svg.clientWidth;let H=207,ymax=Math.max(2, ...P.map(p=>Math.abs(p[1]-p[2]))),step=Math.ceil(ymax/2),
 X=a=>L+(w-L-R)*a/end,Y=n=>87-71*n/(2*step),c='#087f83',r='#c65e37',n='#163d54',line=(a,b,i,j,k,z='')=>'<line x1="'+a+'" y1="'+b+'" x2="'+i+'" y2="'+j+'" stroke="'+k+'" '+z+'/>',
 txt=(a,b,v,al='middle')=>'<text x="'+a+'" y="'+b+'" text-anchor="'+al+'" font-size="11.5" fill="#4b6474">'+v+'</text>';
svg.setAttribute('viewBox','0 0 '+w+' '+H);svg.setAttribute('height',H);
let html='';
for(let j=-2;j<=2;j++)html+=line(L,Y(j*step),w-R,Y(j*step),'#dae7eb')+txt(L-7,Y(j*step)+4,num(j*step,0),'end');
for(let j=0;j<=4;j++)html+=txt(X(end*j/4),179,+((end*j/4).toFixed(2)));
html+=txt(w/2,200,'允许损失 / σ');
P.forEach(([cut,u,v],i)=>{let x=X(cut),z=Y(u-v),x1=i===P.length-1?x:X(P[i+1][0]),color=u>=v?c:r;
 if(u!==v)html+='<rect x="'+x+'" y="'+Math.min(Y(0),z)+'" width="'+(x1-x)+'" height="'+Math.abs(Y(0)-z)+'" fill="'+color+'" opacity=".22"/>'+line(x,z,x1,z,color,'stroke-width="1.65"');
 if(i)html+=line(x,Y(P[i-1][1]-P[i-1][2]),x,z,u===v?(P[i-1][1]>P[i-1][2]?c:r):color,'stroke-width="1.4"')})
svg.innerHTML=html+line(L,Y(0),w-R,Y(0),n)+line(X(t),7,X(t),161,n,'stroke-dasharray="4 3"')+'<circle cx="'+X(t)+'" cy="'+Y(s)+'" r="4.4" fill="'+n+'" stroke="white"/>'
}
el('source').onchange=el('pair').onchange=choose;el('slider').oninput=e=>draw(e.target.value*end/10000);
el('zero').onclick=()=>draw(0);el('half').onclick=()=>draw(.5);
el('prev').onclick=()=>draw(d.points.findLast(p=>p[0]<t)?.[0]??0);
el('next').onclick=()=>draw(d.points.find(p=>p[0]>t)?.[0]??end);
el('chart').onclick=e=>draw((e.clientX-el('chart').getBoundingClientRect().left-L)/(w-L-R)*end);
window.onresize=()=>draw(t);choose()
</script></html>'''
(base/'Explore.html').write_text(page.replace('__DATA__',json.dumps(payload,ensure_ascii=False,separators=(',',':'))),encoding='utf8')
