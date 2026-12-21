# B 线 · 第十三项候选方法贡献

**分开校准跳过一组的机会代价和给另一组加测的收益。** 研究增补包，2026-12-15。保留原论文题名和原主分析。本目录不使用第一至十二项存档里的预测结果来调参。旧结果在形成研究问题时已知，以下开发重用原预测器、训练数据和评价定义。

- 打开 B13_Guide_CN.html 查看中文图解，含可调节的容忍度和逐组结果。打开 B13.pdf 阅读英文方法、证明与实证增补稿。正文与中文导读均不依赖联网，文献外链除外。
- 首次使用建议先跑下面的示例。输出全部保存在新目录，原始归档保持不变。代码仅在本机读取候选表。全部 CSV 按 UTF-8 保存，列名区分大小写。
- 实验设计问题仍是跨组分配固定次数，每个组最终必须推荐一个候选。一个 read 只表示获取一条已有记录中的分数。测试假设读数精确且等价，未模拟技术重复、实际价格或合成成功率。这里的 Caco-2 组由同一实验与骨架定义，与同母体环肽 PAMPA 位点盲测有区别。
- 文章定位和具体文件见 docs/Integration_CN.md。最初诊断在 origin/，历史研究的原始完整材料另见前十二项独立存档。

## 1　Windows 或 Linux 使用方法

建议在解压后的 B13 目录用 Python 3.12 单独环境运行。复算环境的版本在 requirements.txt。若只重算已保存的统计结果，可只安装 numpy、scipy、threadpoolctl 的指定版本。请保留 Python 断言，避免使用 -O。

~~~sh
python -m pip install -r requirements.txt
python -B allocate.py examples/candidates.csv --out my_run
python -B checks/cli_test.py
python -B reproduce.py
~~~

示例读入 68 组共 309 个候选。结果是 136 次测量、20 组跳过，和 examples/output/ 一致。cli_test 核对逐分子的预测、顺序与选择身份，另测无交换空间回退及四类不合格输入。输出目录必须是新目录。

**自己的表**应仅含 group、candidate、smiles 三列，参照 examples/candidates.csv。组号和分子 ID 以字符串读取。请用唯一的候选 ID。同一组应来自同一测量体系，含 3 至 8 个候选，具备相同的有原子类型的 Murcko 骨架。一个骨架只能进入一组。代码排除空骨架、多片段及非立体连接图重复。只差立体化学的候选不能由此模型区分。组按首次出现次序编号，组内按结构哈希打破预测并列。保持输入次序固定，以重现相同的有限抽样。

**查看输出**。schedule.csv 中 read=1 表示纳入清单。一个组内有测量时，推荐所测候选中实测分数最高者，若并列则任取最高者。未测组只推荐 default_if_skipped=1 的候选。forecast_asinh 为预测分数。development_overlap 仅对比本次 Papp 训练和尺度校准集合，与新队列的独立性审查分开。summary.json 记录总预算和校验结果，action_prices.json 的每行按输入组顺序保存所有可行动作。若完整清单未通过模型内检查，将整体回到 Top two。

模型适用于沿用本研究假设的 A→B Caco-2 Papp 研究。输入仅用于计算排序和测量清单。不要将此固定模型直接换名后用于亲和力或其他通透性终点。Ki 迁移实验为各靶点另行训练。外部结果不证明新项目也会获得同等效果。

## 2　三级复现

~~~sh
python -B reproduce.py
python -B reproduce.py --plan
python -B Validation/src/sources.py
python -B ki_source/fetch_ki.py
python -B reproduce.py --raw
~~~

1. 第一条完全离线。核对评估前清单和外部快照哈希、拟合前筛选记录、独立数值测试，从逐组损失复算 290 条策略记录、330 行区间和四份主要统计表。
2. 第二条离线重建 29 个面板的全部策略。从已冻结的开发集折外记录和候选预测开始，重新计算价格、动态规划、回退判据和旧基线，再核对计划哈希和所有统计汇总。
3. 第三、四条需要联网，共取回三份原有来源和 23 份 Ki 表。第五条在临时副本中重新建模、重做计划并从原始表评分。外部 Caco-2 使用归档的 ChEMBL 37 数据，无须重新取数。保留原始行号和字节，避免用 Excel 重存。检查失败时先看版本、平台浮点差异及换行。不要重写锁文件来消除不匹配。三种运行日志分别是 checks/offline.log、offline_plan.log 和 refit.log。全量测试在 Linux 下完成。重新生成工具内的便携模型可在获取原有三张表后使用 python -B src/export.py。

## 3　原计划与额外审计

主计划 PROTOCOL.md 和补充筛选记录 SOURCE_LOCK.md 先于新方案评分。BEFORE_EVALUATION.sha256 对应 104 个文件，锁文件本身的 SHA-256 为 3591cab29361c98b349ca17e8565db9af00cd7bac6aa852c666b730984ce6308。内部冻结可查文件一致性，不等于第三方注册或盲测。后来追加的工具、图表和以下诊断不在这 104 个文件中。

~~~sh
python -B checks/replan.py
python -B checks/reopt.py
python -B checks/reviewer.py
python -B checks/ki_overlap.py
~~~

- 前两条离线。replan 逐一剔除来源文献，重新按 2G 分配和检查，重算 39 次，输出 bench/summary/replan.csv。reopt 做 10,000 次按文献重抽样后完整重新分配，输出 checks/reopt_draws.csv。第零行对应完整原数据。模型和每组的高斯预测抽样保持不变，同一组的重复副本可获得不同动作。结果属于计划外敏感性分析。
- reopt 对模型内检查使用严格的下界加速。每个宽度 0.002 的半开区间，用新方案在左端的累积分布减去基线在右端的左极限。累积分布单调，价格非负，所以这是整个区间上覆盖差的下界。取各组加权平均后，函数 min(c,3c) 单调，积分保留下界。零点跳跃项精确计算。若下界不超过检查阈值加数值余量，则回到逐断点精确检查。最小下界 0.01935，所有重抽样清单都通过。最终实测增益始终按全部真实断点精确计算。
- 后两条需下载 Ki 文件。reviewer 从原始记录独立重算外部结果。ki_overlap 按连接图检查跨靶点复用。删除共享组的诊断保留固定清单，剩余测量总数可能不同。对应日志在 checks/。独立数值检查由另一套代码实现，不代表第三方研究团队已经独立复现。
- 新拟合条件只涉及目标筛选中的公开数据。无湿实验、独立重复或实付成本记录。

## 4　目录与字段

|目录或文件|用途|
|---|---|
|model/Papp.json|发展集训练的 4,096 维岭回归系数、截距、尺度和重叠检查摘要，不使用 pickle|
|Validation/|原预测和先验排除表、来源与拟合程序。原始测量表另行取回。历史资料中的其他相对路径见前十二项源码归档|
|src/datasets.py|训练折外预测、Ki 结构拆分、外部预测|
|src/planner.py|方向校准、动态规划和最小增益检查|
|src/evaluate.py|评估前校验、原始或离线评分、重抽样区间|
|bench/input 与 development|预测输入及训练折外预测、观察的绝对改变量|
|bench/plans|每个面板 10 个策略及其动作、权重和检查值。列表内排名从 0 开始，空集默认第一名|
|bench/losses|每组、每策略、每混合分量的原始评分损失，混合时须按 weight 加权|
|bench/summary|policies 逐策略结果、intervals 成对区间、ki_macro 靶点等权、movement 分解、ki_rosters 入排及 replan 新敏感性|
|external/|92 个检索 ID，ChEMBL 37 数据，筛选与文献核对，候选及最终名册。评分只用 final_roster|
|ki_source/|23 张 Ki 数据的取回脚本、版本清单与许可说明|
|origin/|先前 74 组诊断和独立脚本。重做这一步需指向旧论文的完整 Validation 目录|
|checks/|数值验证、按文献重排、交叉重算、复用核对及日志|

two 代表每组测前二。whole 测整组或跳过。mean 对应 Flexible。robust 是原 Robust。hit 优化精确命中。prefix 是只允许依次增加候选的均值方案，guard 在此基础上加入回退检查。cal 使用校准点估计，stress 加入方向性不确定性，new 再加入回退检查。这里所有面板上 guard 与 prefix、new 与 stress 的清单分别相同。

del_regret 为方案减去固定前二，负值较好。del_hit 为命中率之差，正值较好。least 为相对固定前二的标准化最小增益，正值较好。intervals 中的 least_gain 直接比较 A 和 B。ki_macro 中当 B 非 two 时，least 是两个分别相对 two 的最小增益之差，不能当作 A 和 B 的直接最小增益。直接比较请看 checks/reviewer.log。

## 5　图表与 LaTeX

~~~sh
python -B plots.py
python -B docs/guide.py
pdflatex -halt-on-error B13.tex
pdflatex -halt-on-error B13.tex
~~~

在 B13 目录执行。三幅图均有 PDF 矢量版和 PNG 预览版。图已随包附上，单独编译 LaTeX 可直接执行最后两行。可用 VS Code + TeX Live 完整版或上传 B13.tex、style.tex 与 plates/ 到 Overleaf，将 B13.tex 设为主文件。旧稿无需重编译。

## 6　来源与复用

- 训练与旧回放的 OpenADMET–ExpansionRx 数据依 CC BY 4.0 使用。Biogen 公开表归属与 MIT 许可见 Validation/SOURCES.md 和 Validation/discovery/LICENSE。
- 外部通透性检索采用 CAPRICHO 的 ID 清单，数据来自 EMBL-EBI ChEMBL 37。Ki 采用 MoleculeACE 版本 7e6de0bd2968c56589c580f2a397f01c531ede26。筛选、归一化、分组、排序、指标重算与上游处理的区别见 external/README.md 和 ki_source/README_ki.md。保留各数据源及代码许可和作者标注。归档中适用的 ChEMBL 及改编数据按 [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/) 分享。
- 本材料含 AI 辅助设计、代码实现、分析与起草。若后续并入稿件，按实际分工保留说明并由作者复核。该包为研究增补材料，未进行任何投稿或对外发布。
