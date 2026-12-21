"""Build the self-contained Chinese companion to Fig. 3. Standard library only."""
import csv,json
from pathlib import Path
from fractions import Fraction as Q
from collections import defaultdict
root=Path(__file__).resolve().parents[1]
def read(s):
    with (root/'data'/'f7'/(s+'.csv')).open(encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f))
def key(r):
    return '/'.join(r[k] for k in ('src','A','B','k'))
g=defaultdict(list)
for r in read('paired'):
    g[key(r)].append([int(r['i'])+1,float(r['regret_A']),float(r['regret_B'])])
payload={}
for t in read('areas'):
    rows=sorted(g[key(t)])
    assert len(rows)==int(t['n']) and len({r[0] for r in rows})==len(rows)
    a,b=[sum(Q(str(r[j])) for r in rows)/len(rows) for j in (1,2)]
    assert ('A' if a<b else 'B' if a>b else 'tie')==t['better']
    payload[key(t)]=dict(rows=rows,avg=[float(a),float(b),float(a-b)],rat=[t['shared'],t['personal']])
assert len(payload)==46 and sum(len(i['rows']) for i in payload.values())==11346
demo=payload['caco/flex/whole/0']['rows']
assert [[sum(r[j]<=p for r in demo) for j in (1,2)] for p in (0,.19)]==[[28,30],[37,33]]
html=r'''<!doctype html><html lang="zh-CN"><head><meta charset="UTF-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; script-src 'unsafe-inline'; connect-src 'none'; base-uri 'none'">
<title>差多少，仍算选对？ · 图 3 交互读本</title>
<style>
:root{--ink:#14344a;--a:#007e83;--b:#ae4d25;--gray:#506c7c;--rule:#cbdde1;--l:#e7f5f4;--r:#fff0e6}
*{box-sizing:border-box}body{margin:0;background:#f1f6f6;color:var(--ink);font:15px/1.65 system-ui,"Microsoft YaHei",sans-serif;font-variant-numeric:tabular-nums}
main{max-width:1050px;margin:auto;padding:24px 28px 45px}header{display:flex;justify-content:space-between;border-bottom:1px solid #a9c5cb;padding-bottom:10px;color:var(--a);font-size:12px;letter-spacing:.1em;font-weight:700}
h1{font:700 38px/1.3 "Noto Serif CJK SC",SimSun,serif;margin:20px 0 7px}h2{margin:0;font-size:18px}p{margin:4px 0 10px}small,.note{font-size:13px;color:var(--gray)}
.controls{display:grid;grid-template-columns:1fr 1.44fr 1fr;gap:12px;margin:18px 0 12px}label{font-size:13px;font-weight:600;color:var(--gray)}button,select,input{font:inherit;color:var(--ink);background:white;border:1px solid #a7c5cc;border-radius:5px;padding:8px 11px;max-width:100%;cursor:pointer}
select{width:100%;display:block;margin-top:5px;font-size:14px}button{padding:6px 12px;font-size:14px}button:hover,button[aria-pressed=true]{background:var(--ink);color:#fff}button:disabled{opacity:.45;cursor:default}input[type=range]{flex:1;min-width:95px;accent-color:var(--a);padding:0}input[type=number]{width:116px;cursor:text}
section{background:white;margin-top:16px;padding:20px 23px;border-radius:9px;box-shadow:0 1px 4px #1546590d}
.row{display:flex;flex-wrap:wrap;align-items:center;gap:10px}.between{justify-content:space-between}.a{color:var(--a)}.b{color:var(--b)}
#score{display:grid;grid-template-columns:1fr 1fr 1.04fr;margin-top:18px;gap:10px}.metric{padding:13px 17px;background:#e7eff3;border-top:3px solid var(--ink);border-radius:3px}.metric.a{background:var(--l);border-color:var(--a)}.metric.b{background:var(--r);border-color:var(--b)}.metric strong{font-size:29px;line-height:1.5;display:block}.metric span{font-size:13px}.metric b{font-size:14px}
#plot{display:block;width:100%;height:233px;cursor:crosshair;overflow:visible;margin:9px 0 4px}
#result{padding:10px 14px;border-left:3px solid var(--a);background:#f5f9f9;font-weight:500;margin:15px 0}
#breakdown{display:flex;height:13px;border-radius:2px;overflow:hidden;margin:15px 0 8px}
.insight{display:grid;grid-template-columns:1.04fr 1fr;gap:15px}table{width:100%;border-collapse:collapse;text-align:right;font-size:14px;margin:10px 0}td,th{padding:6px;border-bottom:1px solid #e0ebee}td:first-child,th:first-child{text-align:left}th{color:var(--gray);font-weight:500}details{margin-top:18px;border-top:1px solid var(--rule);padding:14px 0}summary{font-weight:650;cursor:pointer}details p{font-size:14px;color:var(--gray);margin-top:9px}footer{margin:14px 0;color:var(--gray);font-size:12px}
@media(max-width:740px){main{padding:15px}h1{font-size:30px}.controls,.insight{grid-template-columns:1fr;gap:8px}section{padding:15px 12px}#score{grid-template-columns:1fr 1fr;gap:6px}.metric{padding:8px 10px}.metric:last-child{grid-column:1/-1}.metric strong{font-size:23px}.row{gap:7px}#range{flex-basis:95%}.insight{gap:0}button{padding:6px 8px;font-size:13px}header{font-size:11px;letter-spacing:.03em}}
</style></head><body><main>
<header><span>MOLECULAR SCREENING　/　图 3</span><span>探索性分析　·　离线读本</span></header>
<h1>差多少，仍算选对？</h1>
<p>选出最佳分子与避免严重失误，可能需要不同的测量清单。先看精确命中，再把容忍值调至 0.19，观察两张清单的排名。</p>
<div class="controls">
<label>数据集或终点<select id="source"></select></label>
<label>比较的两张清单<select id="pair"></select></label>
<label>可用测量次数<select id="budget"></select></label>
</div>
<div class="row between"><small id="info"></small><button id="reset">回到 Caco-2 示例</button></div>
<section>
<div class="row between"><h2>允许与最优值相差多少</h2><small id="units"></small></div>
<div class="row" style="margin-top:12px"><button id="exact">精确命中</button><button id="demo">0.19</button>
<input id="range" type="range" min="0" step="any" aria-label="容忍值滑块"><input id="value" type="number" min="0" step="any" aria-label="输入容忍值">
<button id="prev" aria-label="上一个断点">←</button><button id="next" aria-label="下一个断点">→</button></div>
<div id="score" aria-live="polite"></div>
<p id="result"></p>
<div class="row between"><b>达标数量差随容忍值的变化</b><small><b class="a">■ A 较多</b>　<b class="b">■ B 较多</b>　虚线为当前容忍值</small></div>
<svg id="plot" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="随着容忍值增加，A 减 B 的达标组数变化"></svg>
<div class="note">点击阶梯图可调整容忍值。左右箭头逐个查看实测断点。各点按损失小于或等于容忍值计入。阶梯面积除以组数等于 B 减 A 的平均损失。</div>
</section>
<div class="insight">
<section><h2>配对结果如何变化</h2><div id="breakdown"></div><div id="labels" class="row between"></div>
<p id="pairinfo" class="note"></p><h2 style="margin-top:18px">哪些选择改变了达标结果</h2>
<table><thead><tr><th>记录索引</th><th>A 损失</th><th>B 损失</th><th>达标</th></tr></thead><tbody id="cases"></tbody></table><small>最多显示六对，按损失差绝对值降序排列。编号由档案中的组或测定索引加一得到。</small></section>
<section><h2>如果更在意某一类失误</h2><p id="penalty"></p>
<table><thead><tr><th>惩罚方式</th><th>斜率比上限</th></tr></thead><tbody id="limits"></tbody></table>
<p class="note">假设惩罚随选择损失而增加，最缓斜率为 1，最陡为 ρ。表中上限表示当前平均损失较小的方案，在所有允许的惩罚下仍不吃亏的最大 ρ。超过上限后存在使排序反转的惩罚。</p>
<p class="note">共享惩罚指每组采用同一条曲线，允许分别设置时则每组可用不同曲线。上限只取决于成对记录，拖动上方容忍值不会改变它。</p>
</section></div>
<details><summary>如何解读这 46 项比较</summary>
<p>选择损失等于组内最优分数减去最终选择的分数，已统一分数方向。并列最优也算命中。分子骨架任务在同一个终点内共享 2G 次测量，激酶任务在每个目标或测定上固定预算。不同任务的损失单位不能直接合并。</p>
<p>灵活分配可以跳过组、测量部分候选或整组。整组策略只允许跳过或测完，每组前二固定测量预测的两个最高分。高斯更新与固定高斯共享初始模型。固定经验清单根据历史记录贪心选择，保护树仅在历史条件分布发生有限变化仍有预期改善时才替换后续测量。</p>
<p>五项骨架任务各有两组对照。三个激酶数据集各有三组对照和四档预算。合计 46 项比较，共用部分分子、目标与测量记录。在这些已保存的决策中，24 项的达标数差随容忍值改变符号，10 项的精确命中与平均损失严格偏好相反的方案。</p>
<p>这些结果来自公开数据回放，阈值分析是在查看原始结果后进行的。图中展示观测值，不能据此推断实验复测通过率或实际费用。主文图 3 和补充材料 S33–S34 解释了重采样与惩罚界。</p></details>
<footer>B 线　·　原始数据来自 data/f7/paired.csv 和 areas.csv　·　可离线使用，无需网络连接</footer>
</main><script>
const data=__DATA__,el=id=>document.getElementById(id),put=(id,s)=>el(id).textContent=s;
const meta={caco:['Caco-2 通透性','log 单位'],bace:['BACE-1 抑制','pIC₅₀ 单位'],ppbr:['血浆蛋白结合','百分点'],micro:['微粒体清除率','反双曲正弦变换单位'],hep:['肝细胞清除率','反双曲正弦变换单位'],davis:['Davis','pKd 单位'],kiba:['KIBA','KIBA 分数'],pkis:['PKIS2','抑制率百分点']};
const names={flex:'灵活分配',two:'每组前二',whole:'整组测量',gauss:'高斯更新',static741:'固定高斯',guard:'保护树',greedy:'固定经验清单'};
const fields=['flex/whole','flex/two','gauss/static741','guard/greedy','gauss/greedy'];
const fmt=(x,n=5)=>x.toFixed(n).replace('-','−'),sgn=x=>(x>0?'+':'')+String(x).replace('-','−');
let item,unit,a,b,n,grid,curve,end,t,L=32,R=18,H=233;
function options(id,pairs,sel){const q=el(id);q.replaceChildren();for(let [v,label] of pairs)q.add(new Option(label,v));q.value=pairs.some(([v])=>v===sel)?sel:pairs[0][0]}
function reset(){options('source',Object.entries(meta).map(([s,v])=>[s,v[0]]),'caco');el('pair').replaceChildren();source()}
function source(){const s=el('source').value;options('pair',fields.filter(f=>Object.hasOwn(data,s+'/'+f+'/'+(fields.indexOf(f)<2?0:8))).map(f=>[f,f.split('/').map(x=>names[x]).join('　与　')]),el('pair').value);pair()}
function pair(){let path=el('source').value+'/'+el('pair').value+'/';const pooled=path+'0' in data;
options('budget',pooled?[['0','共享 '+(2*data[path+'0'].rows.length)+' 次']]:[2,4,8,16].map(k=>[String(k),'每个目标 '+k+' 次']),el('budget').value||'8');
if(!pooled&&el('budget').value==='2'&&!window.setByUser)el('budget').value='8';load()}
function load(){const s=el('source').value,k=el('budget').value;
item=data[s+'/'+el('pair').value+'/'+k];n=item.rows.length;unit=meta[s][1];[a,b]=el('pair').value.split('/').map(x=>names[x]);
put('info',meta[s][0]+'　·　'+n+(k==='0'?' 个骨架组':s==='pkis'?' 列测定':' 个目标')+'　·　平均选择损失越低越好');put('units','损失单位　'+unit);
const freq=new Map([[0,0]]);for(const [,x,y] of item.rows){freq.set(x,(freq.get(x)||0)+1);freq.set(y,(freq.get(y)||0)-1)}
grid=[...freq.keys()].sort((x,y)=>x-y);let h=0;curve=grid.map(x=>h+=freq.get(x));end=grid.at(-1)||1;el('range').max=end;el('value').max=end;el('demo').disabled=end<.19;
const d=item.avg[2];put('penalty',d===0?'两方案损失相同。':(d<0?a:b)+'的平均选择损失更低，绝对差为 '+fmt(Math.abs(d))+'。');
el('limits').innerHTML=item.rat.map((v,i)=>'<tr><td>'+['所有组共享惩罚','各组分别设置'][i]+'</td><td>'+(d===0?'双方相同':v==='inf'?'∞':fmt(Number(v),3))+'</td></tr>').join('');
update(0)}
function update(x){t=Math.min(end,Math.max(0,Number.isFinite(x)?x:0));el('value').value=t;el('range').value=t;
for(let id of ['exact','demo'])el(id).setAttribute('aria-pressed',String(t===(id==='exact'?0:.19)));
el('prev').disabled=t<=0;el('next').disabled=t>=grid.at(-1);
const counts=[0,0,0,0],shifts=[];for(let r of item.rows){let [,x,y]=r;let i=x<=t?(y<=t?1:0):(y<=t?2:3);counts[i]++;if(i===0||i===2)shifts.push(r)}
let [left,both,right,neither]=counts,na=left+both,nb=right+both,d=na-nb;
el('score').innerHTML=[a,b,'A 减 B'].map((label,i)=>'<div class="metric '+(['a','b',''][i])+'"><b>'+(i<2?['A　','B　'][i]:'')+label+'</b><strong>'+(i<2?[na,nb][i]+' / '+n:sgn(d)+' 组')+'</strong><span>'+(i<2?'平均损失 ':'平均损失差 ')+fmt(item.avg[i])+'</span></div>').join('');
put('result','容忍值为 '+t+' 时，'+(d===0?'两张清单达标数相同。':(d>0?a:b)+'多达标 '+Math.abs(d)+' 组。')+(t===0?' 此时只计入并列或单独最优的选择。':' 从精确命中放宽到此处，A 新增 '+(na-item.rows.filter(r=>r[1]===0).length)+' 组，B 新增 '+(nb-item.rows.filter(r=>r[2]===0).length)+' 组。'));
const labels=['仅 A','均达标','仅 B','均未达标'],colors=['#007e83','#4681ad','#c96539','#d5e2e8'];
el('breakdown').innerHTML=counts.map((v,i)=>'<div style="width:'+v*100/n+'%;background:'+colors[i]+'"></div>').join('');
el('labels').innerHTML=counts.map((v,i)=>'<span><b style="color:'+colors[i]+'">■</b> '+labels[i]+' '+v+'</span>').join('');
put('pairinfo','两种清单的达标判断在 '+shifts.length+' 组中不同。其中 '+left+' 组仅 A 达标，'+right+' 组仅 B 达标。');
el('cases').innerHTML=shifts.sort((u,v)=>Math.abs(v[1]-v[2])-Math.abs(u[1]-u[2])).slice(0,6).map(([i,x,y])=>'<tr><td>#'+i+'</td><td>'+fmt(x)+'</td><td>'+fmt(y)+'</td><td class="'+(x<=t?'a">仅 A':'b">仅 B')+'</td></tr>').join('')||'<tr><td colspan="4">当前没有达标判断不同的组</td></tr>';
draw(d)}
function draw(d){let p=el('plot'),w=Math.max(230,p.clientWidth),ww=w-L-R,hh=157,mid=99,m=Math.max(1,...curve.map(Math.abs)),X=x=>L+ww*x/end,Y=y=>mid-y*hh/2/m;
const line=(x,y,u,v,c,extra='')=>'<line x1="'+x+'" y1="'+y+'" x2="'+u+'" y2="'+v+'" stroke="'+c+'" '+extra+'/>',text=(x,y,z,anchor='middle',color='#506c7c')=>'<text x="'+x+'" y="'+y+'" text-anchor="'+anchor+'" fill="'+color+'" font-size="12">'+z+'</text>';
let s='';for(let i of (m>2?[-m,-Math.floor(m/2),0,Math.floor(m/2),m]:[-m,0,m]))s+=line(L,Y(i),w-R,Y(i),'#dde9ed')+text(L-6,Y(i)+4,sgn(i),'end');
let nt=w<450?4:8;for(let i=0;i<=nt;i++){let x=i*end/nt;s+=text(X(x),198,Number(x.toPrecision(3)))}
s+=text(w/2,222,'容忍值（'+unit+'）');
let path='M '+L+' '+Y(curve[0]);for(let i=0;i<grid.length-1;i++){let x=X(grid[i]),x2=X(grid[i+1]),y=Y(curve[i]),c=curve[i]>0?'#007e83':'#c96539';
s+='<rect x="'+x+'" y="'+Math.min(y,mid)+'" width="'+(x2-x)+'" height="'+Math.abs(y-mid)+'" fill="'+c+'" opacity=".22"/>'+line(x,y,x2,y,c,'stroke-width="2"');path+=' H '+x2+' V '+Y(curve[i+1])}
s+=line(L,mid,w-R,mid,'#9fb4bf')+'<path d="'+path+'" fill="none" stroke="#14344a" stroke-width=".9"/>'+line(X(t),15,X(t),181,'#14344a','stroke-width="1.2" stroke-dasharray="4,3"')+'<circle cx="'+X(t)+'" cy="'+Y(d)+'" r="4.6" fill="#14344a" stroke="white" stroke-width="1.6"/>'+text(Math.min(w-65,Math.max(65,X(t))),11,'t = '+Number(t.toPrecision(5)),'middle','#14344a');p.innerHTML=s}
el('reset').onclick=reset;el('source').onchange=source;el('pair').onchange=pair;el('budget').onchange=()=>{window.setByUser=true;load()};
el('demo').onclick=()=>update(.19);el('exact').onclick=()=>update(0);
el('range').oninput=e=>update(Number(Number(e.target.value).toPrecision(5)));el('value').onchange=e=>update(Number(e.target.value));
el('prev').onclick=()=>update(grid.filter(x=>x<t).at(-1)??0);el('next').onclick=()=>update(grid.find(x=>x>t)??end);
el('plot').onclick=e=>{const q=e.currentTarget.getBoundingClientRect();update(Number(((e.clientX-q.left-L)*end/(q.width-L-R)).toPrecision(5)))};
window.onresize=()=>update(t);reset();
</script></body></html>'''
(root/'Thresholds.html').write_text(html.replace('__DATA__',json.dumps(payload,separators=(',',':'),allow_nan=False)),encoding='utf-8')
