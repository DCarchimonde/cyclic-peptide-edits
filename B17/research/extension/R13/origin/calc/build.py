import base64,csv,html,io,zipfile,hashlib
from pathlib import Path
def read(fn):
 with open(fn+'.csv',encoding='utf-8-sig') as f:return list(csv.DictReader(f))
rs=read('actions');s=read('summary')
assert len(rs)==558 and len(s)==9
ps=[r for r in rs if r['endpoint']=='Papp']
assert len(ps)==74 and sum(float(v['delta_reads']) for v in ps)==0
out=Path('..')
v=Path('../../Validation')
readme="""B 线对两项主要比较的事后诊断 | 2026-12-15

从原 B_JCIM_LaTeX_Source.zip 根目录取出 Validation/。保持其结构不变。将 diagnose.py 置于根目录，运行 python -B diagnose.py Validation。所需 numpy 和 scipy 的版本见 Validation/requirements.txt。无需联网，无需重新拟合。结果会重写脚本旁边的 actions.csv 和 summary.csv。运行时需启用 assert。

actions 的组号从 1 开始，按相应终点归档顺序。候选预测排名从 1 开始。delta_reads 是 Robust 减 Top two 的测量数。sim_gain 与 observed_gain 为 Top two 损失减 Robust 损失，分别是模型抽样平均与报告值回放。正值有利于 Robust。最后一列是在两套清单完全不变的条件下，去掉对应组后在其余组重新求共同最不利惩罚的最小增益。只诊断敏感性。不能把删组后的数值冒充预算重新优化的结果。

summary 每行的 omission 和 expansion 分别按是否包含预测第二名分组。保留前二且没有加测的组净收益为零。两列净代价和两列净收益均在各终点的变换单位下求总和，负的净代价表示净获益。最后两列是按各终点校准尺度处理的共同最小增益。各行不可直接相加。Papp_ET 仅更换预测器，复用原 74 组。

原始版本与归属见 Validation/SOURCES.md、PROTOCOL.md 和 ADDENDUM.md。复用两组公开来源 OpenADMET–ExpansionRx 和 Fang et al. 的 Biogen public set。本分析完全基于存档输入、冻结清单和配对结果。新增的精确二项检验仅作为分歧组的补充描述，假定零假设下独立分歧组的胜负对称。没有取代原定配对区间，预算耦合也影响推广。没有训练、选择新算法或独立验证。
"""
bio=io.BytesIO()
with zipfile.ZipFile(bio,'w',8) as z:
 for f in ['diagnose.py','actions.csv','summary.csv']:z.write(f)
 z.writestr('README_CN.txt',readme)
 z.write(v/'SOURCES.md','SOURCES.md');z.write(v/'discovery/LICENSE','Biogen_LICENSE.txt')
 z.writestr('INPUT_SHA256.txt',''.join(hashlib.sha256(t.read_bytes()).hexdigest()+'  '+str(t.relative_to(v.parent))+'\n' for t in sorted([*(v/'inputs').glob('*.json'),*(v/'frozen').glob('*.json'),v/'results/group.csv',v/'results/policies.csv'])))
data=base64.b64encode(bio.getvalue()).decode()
page="""<!doctype html><html lang="zh-Hans"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>B 线 · 两项主要比较的事后诊断</title><style>
body{margin:0;background:#f4f8f9;color:#173548;font:16px/1.7 system-ui,'Microsoft YaHei',sans-serif}main{max-width:1020px;margin:28px auto;padding:2.5vw 4vw;background:white}h1{font-size:clamp(24px,4vw,35px);line-height:1.28;margin:8px 0 18px}h2{line-height:1.4;font-size:22px;margin-top:32px;border-top:1px solid #bdd5df;padding-top:20px}strong,a,.pos{color:#007876}a{font-weight:650}p{max-width:920px}small,.tiny{color:#496376;font-size:14px}.neg{color:#a13e21}.tab{overflow:auto}table{white-space:nowrap;border-collapse:collapse;width:100%;font-size:14px;font-variant-numeric:tabular-nums}th,td{text-align:right;border-bottom:1px solid #e1ebee;padding:8px 9px}th{background:#edf5f6;color:#34566a}td:first-child,th:first-child{text-align:left}tr.mark{background:#fff5e7}summary{cursor:pointer;font-weight:bold;padding:12px 0}details{border-top:1px solid #d8e4e7;margin-top:18px}section{padding:13px 18px;background:#eef8f7;border-left:4px solid #007876}select{padding:7px;color:#163949;font-size:14px;background:white;border:1px solid #b0c8cf}svg{display:block;width:100%;max-width:850px;margin:12px auto}.graph{overflow:auto}svg text{font-family:system-ui,'Microsoft YaHei',sans-serif;fill:#153448;font-size:16px}@media(max-width:580px){svg{min-width:630px}}@media print{main{margin:0}details,summary,svg,table{break-inside:avoid}a{display:none}}
</style><main><small>分子筛选 · 研究规划部　/　2026 年 12 月 15 日　/　事后诊断</small>
<h1>同样用 148 次测量，哪里估错了收益？</h1>
<p>74 个通透性组，每组推荐一个分子。两项主要比较使用了不同的对照。第一项的方向符合预期，但差异仍不确定。第二项在记录值上连方向都变了。以下保留全部 74 组和原始判据。</p>
<h2>一　Flexible 与 Whole 的差异有多确定？</h2>
<p>Whole 只允许整组测完或整组跳过。Flexible 还允许只测一部分。两者都优化预测平均收益。只要推荐的分子达到组内最高记录值就算精确命中，允许并列。</p>
<div class="tab"><table><tr><th>观察指标</th><th>Flexible</th><th>Whole</th><th>差值</th><th>配对 95% 区间</th></tr><tr><td>平均选择损失</td><td>0.31418</td><td>0.36825</td><td>−0.05407</td><td>−0.16847 至 +0.05562</td></tr><tr><td>命中率</td><td>46/74</td><td>50/74</td><td>−5.41 个百分点</td><td>−16.22 至 +5.41</td></tr></table></div>
<p>40 组都命中，18 组都没命中。命中差只来自 16 组，其中 6 组仅 Flexible 命中，10 组仅 Whole 命中。两个配对区间都跨零。逐一去掉任意一组，两个差值的方向都保持，但该敏感性检查不能代替区间。此处区间来自评分前固定的配对重抽样方案。</p>
<h2>二　Robust 相对 Top two 的预测为何落空？</h2>
<p>Top two 固定测每组前两名。Robust 跳过 15 组，腾出 30 次测量分给 29 组，另有 1 组把第二名换成第三名，其余 29 组不变。这里 Robust 和 Flexible 恰好选择同一张清单。比较结论随对照改变。</p>
<div class="graph"><svg viewBox="0 0 840 241" role="img" aria-label="预测与记录值的收益代价分解"><rect width="840" height="241" fill="#f7fafb"/><text x="18" y="25" font-weight="700">普通选择损失的变化</text><text x="820" y="25" text-anchor="end">各组加总，asinh 单位</text>
<text x="180" y="59" text-anchor="middle">漏测第二名的净代价</text><text x="560" y="59" text-anchor="middle">保留前二后加测的收益</text><text x="780" y="59" text-anchor="middle">净收益</text><line x1="398" y1="72" x2="398" y2="192" stroke="#234252"/>"""
for i,(c,g,net) in enumerate([(2.696917,4.675305,1.97839),(6.127330,5.359836,-.76749)]):
 y=85+i*59
 page+=f'<text x="17" y="{y+21}">'+['预测','回放'][i]+f'</text><rect x="{398-c*51}" y="{y}" width="{c*51}" height="34" fill="#be5834"/><rect x="398" y="{y}" width="{g*51}" height="34" fill="#057e80"/><text x="384" y="{y+23}" text-anchor="end" style="fill:white">−{c:.3f}</text><text x="412" y="{y+23}" style="fill:white">+{g:.3f}</text><text x="780" y="{y+23}" text-anchor="middle" font-weight="bold">{net:+.3f}</text>'
page+='''<text x="398" y="213" text-anchor="middle">0</text></svg></div>
<section><b>低估的代价超过了多得的收益。</b> 加测组比预测多收回 0.685 个变换单位。漏掉第二名的 16 组比预测多损失 3.430，其中 7 组变差，9 组持平。全体 74 组合计净损失增加 0.767，平均每组增加 0.01037。</section>
<p>原定的第二项判据还允许不同的错选代价。把损失除以校准尺度后，先对所有组使用同一条惩罚函数，再取对 Robust 最不利的情况。这个<strong>最小增益</strong>在模拟中是 +0.02479，在报告值回放中是 −0.05275，配对 95% 区间为 [−0.35148, +0.07098]。它与上图的普通损失合计量纲不同。</p>
<p>第 10 组的预测首选与实测最高分相差 2.706。测前两名后只差 0.645。逐一留出一组、保持其他组的原始选择并重算共同惩罚时，只有留出这一组使最小增益变正。它是值得研究的真实错误，必须留在原分析中。</p>
<h2>三　下一轮要检验什么？</h2>
<p>先在开发材料中分别估计放弃前两名组合的损失和加测候选的收益，用不参与模型拟合的组校准估计。按完整预算比较整张清单，考虑估计误差后把握不足时保留 Top two。事先固定模型、默认清单、主要指标、去重和分析规则，在另一批未参与制定方案的同方向 Caco-2 Papp 数据上检验。若所有组都保留前两名，增益是零，只能说明回到基线。不能将本次观察的 2.27 倍直接当作可泛化的修正系数。</p>
<details><summary>查看 74 个通透性组明细</summary><label>按动作筛选　<select id="act"><option value="">全部</option><option value="skip">跳过</option><option value="omit_second">换掉第二名</option><option value="expand_pair">加测</option><option value="keep_pair">保留前二</option></select></label> <span id="n">74 组</span>
<p class="tiny">候选按预测排名编号。增益为 Top two 的损失减 Robust 的损失，正值有利于 Robust。末列按剩余 73 组重算标准化最小增益，没有重分配预算。浅橙色标记第 10 组。</p><div class="tab"><table id="pairs"><thead><tr><th>组号</th><th>动作</th><th>所测排名</th><th>测量数变化</th><th>预测增益</th><th>记录值增益</th><th>剔除此组后最小增益</th></tr></thead><tbody>'''
def fmt(x):
 y=float(x); c='pos' if y>1e-6 else 'neg' if y< -1e-6 else ''
 return f'<td class="{c}">{y:+.5f}</td>' if abs(y)>1e-6 else '<td>0</td>'
for r in ps:
 i=r['group'];c=r['action']
 lab={'skip':'跳过','omit_second':'换掉第二名','expand_pair':'加测','keep_pair':'保留前二'}[c]
 page+=f"""<tr data-k="{c}" class="{'mark' if i=='10' else ''}"><td>{i}</td><td>{lab}</td><td>{r['rank_list'].replace('skip','—')}</td><td>{int(r['delta_reads']):+d}</td>{fmt(r['sim_gain'])}{fmt(r['observed_gain'])}{fmt(r['loo_least_gain'])}</tr>"""
page+='''</tbody></table></div></details><details><summary>其他终点是否也有同样的问题？</summary><p>8 个岭回归终点里，2 个的观察最小增益为正。Papp_ET 是同一批组的树模型敏感性分析。不能把它视作第九个独立终点。各终点样本可能重用。</p><div class="tab"><table><tr><th>终点</th><th>组数</th><th>漏测第二名</th><th>预测最小增益</th><th>观察最小增益</th></tr>'''
for r in s:page+=f"""<tr><td>{r['endpoint']}</td><td>{r['groups']}</td><td>{r['omissions']}</td>{fmt(r['sim_least'])}{fmt(r['observed_least'])}</tr>"""
page+='''</table></div></details><h2>核查与复算</h2>
<p class="tiny">使用论文存档 Validation 内的预测、冻结选择、配对数据与 S40 的 10,000 次配对重抽样结果。新增分解、逐一留出均为事后诊断。没有新增实验、样本或价格。未更改原稿及两个主检验。</p><p><a download="B_Diagnostics.zip" href="data:application/zip;base64,'''+data+'''">下载复算脚本、九套汇总和 558 行分组记录（ZIP）</a></p><p class="tiny">用浏览器打开此 HTML 后可下载附件。脚本读取上版完整 LaTeX 源码包中的 Validation 文件夹。原始来源见附件内的 SOURCES.md。</p></main><script>document.getElementById('act').onchange=function(){let n=0;for(let tr of document.querySelectorAll('#pairs tbody tr')){tr.hidden=!!this.value&&tr.dataset.k!==this.value;if(!tr.hidden)n++}document.getElementById('n').textContent=n+' 组'}</script></html>'''
(out/'B_Papp_Diagnosis.html').write_text(page)
with zipfile.ZipFile(io.BytesIO(bio.getvalue())) as z:assert z.testzip() is None
print('export',len(page),len(data))
