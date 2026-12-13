# 在 PyCharm 运行 B 线

**[B93–B112 复现说明](REFERENCE_RESULTS.md)**　仅核对实验文件可直接运行 `python -X utf8 run_reference.py`。PyCharm 的 `B_108_Reference` 复算四个核心实验，结果写入新的 `runs/reference_*` 目录。

在 Anaconda Prompt 的仓库根目录运行 `SETUP_WINDOWS.cmd B`。用 PyCharm 单独打开 `B_PAMPA`，绑定 `B_ENV_OK` 后显示的 Python 3.12 解释器，运行 `B_01_Quick`。以下是从 `B_PAMPA` 目录手动安装和运行同一个 CPU 环境的等价命令。

```bat
conda create -n cyc_b --override-channels -c conda-forge python=3.12 pip -y
conda activate cyc_b
python -m pip install torch==2.5.1+cpu --index-url https://download.pytorch.org/whl/cpu
python -m pip install -r configs\requirements_edit_cpu.txt
python -X utf8 run_b.py quick
```

| PyCharm 配置 | 计算 | 新输出 |
|---|---|---|
| B_01_Quick | 用已拟合编辑模型重算 Kelly 两个位点，并给 12 种方法已有预测重计指标 | kelly.csv、rescore.json |
| B_02_Baseline | 从 PAMPA 表重训原有 200 棵 ExtraTrees | audit/audit.json |
| B_03_Pairs | 从实测表和化学图重建母子配对与排序组 | pairs/edits.csv、pairs/summary.json |
| B_04_Train_CPU | 下载并校验冻结 ESM-2、ChemBERTa，构建位点特征，重训本研究轻量模型和基线 | encoder_run.json、model/metrics.csv、model/per_parent.csv、model/uncertainty.csv |
| B_05_Series_CPU | 按 8 个独立化学系列逐折重训本研究模型 | series/metrics.csv |
| B_06_Conformation | 在相同分子和完整候选集合上重建构象消融 | conformation/ |
| B_07_Train_CUDA | 在支持的 GPU 上提取两种编码，再于 CPU 拟合同一组模型 | encoder_run.json、model/metrics.csv |
| B_08_External | 核查 Ly 等发表的三个候选面板，用冻结的四个模型预测符合定义的位点 | summary.json、candidate_audit.csv、frozen_overlap.csv、encoder_exclusions.csv、predictions.csv |
| B_09_Measured_Squares | 在冻结实测表内找齐同方案的母体、两个单点和双点，比较四者的 PAMPA | summary.json、squares.csv |
| B_10_Square_Selection | 已知两个单点的实测值时，对同一母体的多个双点候选进行盲选对照 | summary.json、by_series.csv |
| B_11_Source_Panels | 在冻结表以外的文献来源中寻找单点位点对照，保存四个冻结模型的预测 | summary.json、source_panels.csv、source_options.csv、predictions.csv |
| B_12_Pairwise_Rank | 同母体成对排序及逐系列留出 | paired_regret.csv、site_scores.csv、fitted/ |
| B_13_Hosono_Panel | 复用 B_12 比较 CP1 的五个单点变体 | panel_choices.csv、frozen_overlap.csv |
| B_14_Support_Design | 用已有测量回放两种等预算校准策略，CPU 离线 | paired_effects.csv、design_overview.csv |
| B_15_Support_Challenge | 复核 B_14 并留出整批子库，对照其他选样策略，CPU 离线 | challenge.csv、replay_check.csv |
| B_16_Query_Design | 为给定的一批待预测结构挑选 16 个校准面板，整子库留出 | query_design.csv、challenge_replay.csv |
| B_17_External_Transfer | 只用 Kelly 的测量为 Ly 三个母体选择位点，CPU | external_transfer.csv、external_parents.csv |
| B_18_Source_Swap | 固定待测子库与预算，互换校准数据来源，CPU | source_swap.csv、prior_ablation.csv、ly_margins.csv（有本地 B_17 时） |
| B_19_Budget_Batch | 包含 B_18，依次比较 10 种选位与测量策略，CPU | B_return.zip |
| B_20_Evidence_Batch | 一次运行 B_20 结构支持匹配和 B_21 已测母体信息复用，CPU | B_return_20.zip |
| B_22_Coverage_Challenge | 结构覆盖选样在新分组、等开销和跨子库下的表现，CPU | B_return_22.zip |
| B_25_Entity_Audit | 审计购买清单，限定实付分子数做八种选样对比，尝试建立新来源附件索引 | B_return_25.zip |
| B_28_Heldout | 隔离选样池与评估子库，比较选位损失、分组不确定性和实测标签方向，重试附件 | B_return_28.zip |
| B_32_Decision | 同等预算下比较预排与逐对更新，重复随机选样，离线核对公开附件 | B_return_32.zip |
| B_36_Switch | 校准后的改判、逐对删除复核、全部测量子集和两个外部来源排查 | B_return_36.zip |
| B_41_Reference | 同一组测量下比较四种初始模型，另做两个关联的文献案例 | B_return_41.zip |
| B_45_Diagnostics | 测量信息、选样预算、结构特征、误差和原子映射 | B_return_45.zip |
| B_50_Transfer | 交换查询、八档预算、文献案例和逐子库重选 | B_return_50.zip |
| B_55_Choice | 位点决策价值与 D-opt 同预算比较、外部结构初筛 | B_return_55.zip |
| B_62_Exchange | 固定 D-opt 信息下限与外部预测锁定 | B_return_62.zip |

每次运行都会打印独立的 runs 子目录。quick 和 baseline 的输入已随仓库提供。pairs、train、series 会按需从作者固定版本获取原始测量表，conformation 会获取 4D 描述符表。两个 CSV 的直接下载地址、落盘路径和 SHA-256 均见 [data/sources.json](data/sources.json)。train 和 series 的首次运行需要从 Hugging Face 获取两个模型；权重约 44 MiB，后续沿用本机 cache。可以从能访问模型仓库的机器复制完整 cache/weights 目录，代码会核验权重。CPU 与 GPU 的特征分别缓存，配对构建和两种训练作业按顺序复用同一份缓存。要重新生成特征，可将对应 features 目录改名后再运行。

固定测试共有 1,545 个选项、460 个可排名母体、1,028 条可度量增量。历史对照和当前模型比较见 README.md。外部模型的原生拟合各有专用环境、训练结构重叠表及命令，见 results/references/README.md（固定留出）和 results/references_series/README.md（八系列）。quick 会读入已归档的外部预测统一重评分。4D 模式读取已发布的构象描述符，原子轨迹不在这个计算步骤中。

如使用 RTX 4090 的 Linux 实例，安装同版本 torch==2.5.1+cu124，索引改为 https://download.pytorch.org/whl/cu124，随后运行 `python -u run_b.py train --device cuda --threads 2`。查看 encoder_run.json 中的 GPU 名称、CPU/GPU 单分子特征差值和输出路径。

## Ly 等的外部位点比较

在 B 窗口用 `cyc_b` 选择 `B_08_External`，或在本目录运行 `python -X utf8 run_b.py external`。首次运行尝试从美国国家医学图书馆 PubMed Central 的公开存档取得作者结构 CSV。如果网络不可用，在论文的 Supporting Information 下载 **SMILE data (CSV)**，原样另存为 `data/raw/ly2024_smiles.csv`，重跑同一入口。[Ly 等，J. Med. Chem. 2024，DOI 10.1021/acs.jmedchem.3c02162](https://doi.org/10.1021/acs.jmedchem.3c02162) · [PMC 原文及附件](https://pmc.ncbi.nlm.nih.gov/articles/PMC10946398/)

表 3 的 14a 和表 4 的 18a、19a 各与同编号 c、d、e 三个实测选项比较。逐个核对手性结构、可逆的单处主链 N-甲基化和对称等价位点。每个母体须有至少两个不同的合适选项，只有模型能表示整组时才输出该组预测。未解决的化学结构或编码问题分别列在 candidate_audit.csv 和 encoder_exclusions.csv。这些面板彼此相关，同属一篇研究。

对冻结八系列分别比较整分子和完全去目标 N-甲基的骨架。任一精确重叠或指纹相似度达到原方案的 0.80 即标记有关联，另查 6,941 条原 PAMPA 记录中的精确重叠。该结果覆盖本项目的实验数据。四个头读取原提交 `19fe374` 的拟合权重。输入步骤只使用结构，数值预测写入独立的 `runs/external_…/predictions.csv`。在原文核对实验时，表中是 **−log₁₀Pe**，相对母体的 log₁₀Pe 增量取母体表值减去改造体表值。优先比较同一母体内的首选位点与首选损失，并结合原表的重复测量误差解读。

控制台末行 `B_EXTERNAL_OK` 表示核查已完成。rankable 为有至少两个合适位点的面板数，scored 为完整获得预测的面板数，linked_series 为与受查结构或骨架关联的冻结系列数，snapshot_matches 为在原 PAMPA 表中完全重合的受查化合物数。summary.json 保存来源与指纹。原始第三方 CSV 仅在用户本机使用。

## 实测双位点组合

用现成的 `cyc_b` 环境运行 `B_09_Measured_Squares` 或 `python -X utf8 run_b.py squares`。入口只读取已随包分发的冻结配对表，逐条沿用原单点实验的质控、系列、划分与测量方案。一个可用的四分子组包括同一方案下都有定量实测的起始母体、在它两个不同位置分别新增一个甲基所得的两个分子，以及由这两条路径得到的同一个双点产物。起始母体可能已带其他 N-甲基。沿两条路径均须能用归档原子映射对上另一个位点；未解决的映射单列计数。

`squares.csv` 保留四个分子、四条原始配对的标识及实测 log₁₀P 值。每组记录双点相对母体、相对两个单点中较好者的增量，以及双点增量和两个单点增量之和的差。后者大于零表示超过对数标度下的简单相加。汇总按原系列与数据划分列出，多个组可共用分子；次数仅描述这批实测数据。表中“提高”按已记录的点估计和数值精度计算。各比较未设实验显著性阈值。零个合格组也会正常报告。


## 用已测单点选择双点

在 PyCharm 打开 `B_PAMPA`，项目解释器选 `cyc_b`，运行 `B_10_Square_Selection`。手动配置时脚本选 `run_b.py`，参数填 `square-selection`，工作目录选 `B_PAMPA`。使用本地 CPU 和随包冻结的配对表，已有 B_09 的运行目录可以保留。控制台完成行以 `B_SQUARE_SELECTION_OK` 开头，回传此行及本次的 `summary.json`。

在同一来源、系列、测量协议、骨架和母体内，至少有两个不同双点产物可选才计入排序。三种方法分别按对数通透性可加、按较好的单点和按均匀随机选择。两个单点已有实测是本分析的输入条件。双点实测值仅用于事后计算选中最优的概率和相对最优的通透性损失。相同预测随机打破平局，使用其精确期望。多个路径指向同一产物时先合并，再计一次选项。先对同一母体的多个测量面板取均值，再按系列和数据划分报告。单一选项的面板可用于描述可加性偏差。Kelly、Townsend 等来源各自的样本数见 `interactions.csv`。本项是 B 论文的组合改造扩展分析。

## 从新增文献寻找单点位点对照

在 PyCharm 的 B_PAMPA 项目中选择 `B_11_Source_Panels`，点击运行。沿用 `cyc_b` 和本地 CPU。手动配置使用脚本 `run_b.py`、参数 `source-panels`、工作目录 `B_PAMPA`。

程序比较原始冻结表的全部来源与 LiteFold 镜像中 CycPeptMPDB 的 PAMPA 专表，原作者的结构、文献化合物编号、检测限和 PAMPA 字段用于还原候选对照。同篇文献中，同一化学母体至少要能通过两种不同的单点主链 N-甲基化得到带实测记录的产物。允许母体本身未测，此时仍可以比较子体。同结构的记录若存在不同实验值，保留原值供原文回查。只使用能往返验证的结构编辑。

在至少两个选项有点估计的面板上，四个冻结模型给全部可表示的选项打分。预测输入只含结构和位点。先保留预测，再回原论文核对测量方法、实验分组、单位及检测下限。`priority_review` 计数要求面板内全部有效结构选项有点估计、母体和选项在旧原始表中均无精确重复，并通过与八个冻结系列的整分子及去甲基骨架相似性筛查（Tanimoto < 0.80）。B_08 已研究的 Ly 2024 单独标记。来源尚待核实的面板及编码失败记录也会落盘。数据卡的行级 train/test 划分不参与评测。

首次自动下载固定版本的 PAMPA 专表，约 45 MB。若下载失败，可将下方固定文件原样保存为 `B_PAMPA/data/raw/litefold_pampa.jsonl`，然后再次点击该配置。SHA-256 为 `af478487cffd11d79d0554662fccff40d4bdba9377d70d9ea6087a46db33db20`。该步只在本地生成结果。请回传 `B_SOURCE_PANELS_OK` 行和本次 `summary.json`；具体原文复核可使用 `source_options.csv` 中的文献编号。

[PAMPA 专表固定下载](https://huggingface.co/datasets/LiteFold/CycPepMPDB/resolve/0a897997d32c66c1570490d77b15ffbc4abf3410/tables/peptide_cycpeptmpdb_CycPeptMPDB_Peptide_Assay_PAMPA.csv.jsonl) · [镜像数据卡](https://huggingface.co/datasets/LiteFold/CycPepMPDB) · [CycPeptMPDB 数据库原文](https://doi.org/10.1021/acs.jcim.2c01573)

## B_12 同母体位点成对排序

在 PyCharm 的 B_PAMPA 项目中选择 `B_12_Pairwise_Rank`。脚本为 `run_b.py`，形参为 `pairwise-rank`，工作目录为 `B_PAMPA`。调用原有 `cyc_b` 环境和 B_04 的 CPU 编码缓存。在 GitHub ZIP 中更新文件时，合并到原仓库可复用 `cache/` 和已有运行记录。

本轮比较两个训练头的首选位点。两者使用相同的分折、网络宽度、随机种子、对照和训练目标。一个读取原子化学与编辑位点，另一个增加全局和位点对齐的肽序列表征。对同一母体、同一实验条件下的两个实测变体，用分数差学习哪个位点较好。实测并列提供对称目标，每个可排序母体的训练总权重相同。训练、早停与测试分别使用原八折的 train、valid、test 系列。早停由验证母体首选损失决定。训练出的分数只表示优先顺序。

首要比较为融合排序头相对同折重训 CycDelta 的逐母体首选损失差。负值表示融合排序头在这组母体上损失较小。另报相对仅化学排序头、原回归头和随机选位的差异、按系列成对重采样的区间、各系列明细。八个已用于既往比较的系列属于开发证据，独立来源的整组实测可用于下一步验证。输出 `site_scores.csv`、`comparison.csv`、`per_series.csv`、`paired_regret.csv` 和各折参数。请回传 `B_PAIRWISE_RANK_OK ...`、`comparison.csv` 和 `paired_regret.csv`。

## B_13 五个位点的文献实测对照

B_12 的 16 个排序头已在八折上完成拟合。本次使用的数据见 [B_12 的成对损失表](results/pairwise_rank/paired_regret.csv)。以同母体排序用的化学模型为参照，显式融合的逐母体首选损失增加了 0.00927 个对数单位，六个可排序系列中有零个取得更低损失。以同折重训的 CycDelta 为参照，损失增加了 0.03268，系列重采样区间跨过零。

B_13 使用 Hosono 等图 2 的一个母体 CP1 和五个单点 N-甲基变体 MP1 至 MP5。图 2c 中这五个变体的 PAMPA 实测均值以 MP4 最高。只从原图读取首位，完整重复测量及其误差需要原始数表。结构按图 2a、2b 重建，验证六个 α 碳的手性和五处单编辑回构。预测输入只含结构。八折各自对五个位点排序，再按平均名次选首位，化学与融合模型分别作答，并列首位均分命中。[原始论文及图 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC10023679/)

在 PyCharm 选择 `B_13_Hosono_Panel`。手动配置用 `run_b.py` 和形参 `hosono-panel`。程序使用 CPU，读取 `B_PAMPA/runs` 下最近一次完成的 B_12 的权重。要指定旧批次，可在形参后加 `--b12-run "完整的 B_12 运行目录"`。输出保存于新的运行目录。

`panel_choices.csv` 给出两种模型的首选、并列数、命中和折数。先查看 `summary.json` 及 `frozen_overlap.csv` 确认六个结构是否见于原 PAMPA 快照，或与冻结系列共享结构、去甲基骨架或达到原规则的相似度门槛。出现重合时，`all_eight` 属于相关系列案例。若有在拟合和早停时均未使用关联系列的外折，另列 `linked_series_held_out`。这个回顾性实验的实验单位是一个母体；八折给同一母体打分，只产生一次位点选择。回传 `B_HOSONO_PANEL_OK ...` 与 `panel_choices.csv`。

[回传结果](results/hosono_panel/panel_choices.csv) 显示两个模型按八折平均名次均选 MP1。排除拟合和早停阶段用过关联系列的折后，还剩一折，化学模型选 MP3，融合模型选 MP2。两者均未命中 MP4。六个结构在旧 PAMPA 快照均有匹配，这个案例不增加独立外部系列数。

## B_14 固定预算下先测哪些位点

用 GitHub ZIP 中的 B_PAMPA 合并更新本地同名目录，保留原有 runs 和 cache。在 PyCharm 打开 B_PAMPA，使用 cyc_b 和 **B_14_Support_Design**，手动配置为 `run_b.py`、形参 `support-design`。本步独立读取仓库里的测量和留出预测，无需重新编码、下载权重、重跑 B_12 或做新实验。请回传 `B_SUPPORT_DESIGN_OK ...` 和本次运行的 `paired_effects.csv`。异常时发最后十行。

### 问题和比较

拿到一个已有部分 PAMPA 数据的新系列，如果只能先看 16 个母体各两个位点的测量，按结构挑选这 16 组，能否比随机挑选更准确地为其余骨架选位？该问题允许用同系列的少量标签，原来的完全未见系列任务单列。这里回放的是已收录且两个变体均可定量的面板。实际开展实验时的合成失败、检测限和协议成本没有计入预算。

- 只用可支持批量分组的 Townsend（636 个母体）和 Kelly（458 个母体）。按去 N-甲基后保留手性的骨架分五折，重复 20 次。每一轮每个母体恰好被留出一次。逐一核对母体、变体不跨骨架和原始零样本损失。其他小系列留在既有零样本报告中。
- 每折从另四折中有双选面板的每个骨架随机取一个双选母体，作为两种策略共用的候选池。同一母体的两个位点必须同协议。挑选时不使用数值、预测误差或测试折的结构分布。两种策略都取各自顺序的前 4、16、32 组，对应每折 8、32、64 个不同变体的已有测量，均无需母体实测值。每折单独模拟一笔预算。
- 对每个选项计算三个带手性的 Morgan 计数表示。半径 2 的母体结构、半径 3 的变体减母体有符号差、以编辑氮为中心到半径 6 的环境。每类归一化后取余弦相似度。选项核为后两项的均值乘以（1 + 母体相似度）/ 2。面板的表示取两个选项之差。
- 随机策略均匀打乱共用候选池。结构策略在同一池内逐步选择能最大幅度降低所有候选面板差值总剩余方差的面板。以差值核矩阵 C 开始，候选 j 的下降量是第 j 列的平方和除以 C[j,j] + 0.25，选中后减去该列与自身外积除以同一分母。此量由结构计算，用于选样。
- 揭开已选面板的测量后，同一核岭回归拟合两位点实测差与预测差之间的残差，正则固定 0.25，无截距。加回原预测后作选择。原预测来自留出整个目标系列的 chem_site、explicit_edit 和同折重训的 CycDelta。no_prior 仅用校准样本，零预算时等同均匀随机选位。B_12 的序数分数保留在原独立实验中。

### 阅读输出

本轮事先指定的主比较是每折 16 个双选面板，固定 chem_site，结构选样相对随机选样的首选损失差。两系列各一行，见 paired_effects.csv 的 primary=True。**负值**代表减少损失。另查与冻结模型的差以判断增加实测信息本身是否有用。若两系列方向不一致，按系列报告差异。融合和化学模型在相同预算、相同样本上的差另列。不能把回顾性校准成绩当成独立外部验证。

首选损失是实测最优与所选变体的 log10 PAMPA 差，越小越好。命中率越高越好，按原基准规则处理并列。主要结果按母体等权，另报骨架等权结果。split_p10 和 split_p90 描述重复划分的波动。重复划分共享分子，不能将 20 次划分当成 20 个独立系列或据此推断显著性。design_overview.csv 记录每种方法的绝对表现。by_repeat.csv、分折清单、校准顺序和压缩的逐选项分数可用于复核。

## B_15 选样策略的对照与跨子库评估

在原来的 B_PAMPA 工程使用 cyc_b 运行 **B_15_Support_Challenge**。手动配置用 `run_b.py`，形参 `support-challenge`。仓库已包含 B_14 实测回放的[汇总表](results/support_design/paired_effects.csv)以及原始输入。无需重新训练编码器或下载新数据。请回传 `B_SUPPORT_CHALLENGE_OK ...` 及 `challenge.csv`。若输出 REVIEW，请同时发 `replay_check.csv`。如果报错，请发日志末十行。

本轮固定每次 16 个双选面板，合计 32 个变体测量。先按 B_14 的 20 轮五折划分复算，核对两个系列中结构选样与随机选样的损失和命中率、骨架等权损失差及获胜次数。然后以 protocol_id 为单位逐一留出完整实验子库，校准候选池再排除测试子库内出现过的全部去甲基骨架。每次划分从剩余每个可用骨架抽一个双选面板，所有选样策略共用候选池和相同的 chem_site 残差校准器。

| 方法 | 选样规则 |
|---|---|
| coverage | 沿用 B_14，逐步最大化候选池中位点差的总方差降幅 |
| parent_maxmin | 首个母体随机，此后选择与已入选集合最不相似的母体，以带手性、半径 2、2048 位 Morgan 指纹的最大 Tanimoto 相似度衡量 |
| contrast_d_opt | 在同一位点差核上逐步选条件方差最大的面板，作贪心 D 最优对照 |
| quota_random | 固定 coverage 从各子库选取的个数，在对应子库内无放回随机抽取 |
| random | 均匀无放回选样 |

B_15 的主比较在看到 B_14 后指定。看 `primary=True` 的两行，分别回答两个系列中整子库留出时 coverage 能否优于 parent_maxmin。d_regret 为前者减后者，负值有利。d_hit 为命中率差，正值有利。d_backbone、d_sublibrary 分别对骨架和子库等权。omit_min 和 omit_max 在固定预测下依次删去一个测试子库的评分贡献，描述结果是否由单一子库驱动。另列未校准的化学预测、无先验、显式融合和 CycDelta 对照，其中后三者使用与 coverage 完全相同的测量。

每个子库作为测试集一次，20 轮只改变校准面板抽取及选样中的随机选择。不同折可以复用训练样本。该回顾性评估使用原来的两个化学系列，不能当作外部队列验证。逐母体、逐子库和逐轮结果、分折清单与选样顺序保存在同一目录。

[B_15 的回传汇总](results/support_challenge/challenge.csv) 显示，留出整批实验子库时，Kelly 的 coverage 优于母体 MaxMin 和位点差 D-最优设计。Townsend 的 D-最优设计在这三者中损失最低。

## B_16 已知待预测结构时的校准选样

在原 B_PAMPA 工程使用 cyc_b 运行 **B_16_Query_Design**。手动配置用 `run_b.py`，形参 `query-design`。这是看到 B_15 后确定的探索性实验。此次使用仓库已有数据，CPU 离线运行。回传 `B_QUERY_DESIGN_OK ...` 和 `query_design.csv`。如收到 REVIEW，回传 `challenge_replay.csv`。如遇异常，发最后十行。

实际交给模型的是一批具体母体和各自可测的改造位点。B_16 在选校准样本时开放这些结构与位点清单，测试 PAMPA 数值仅用于评价。校准池排除目标子库及其全部骨架，固定选 16 个双位点面板。沿用 B_15 的折、候选池、随机抽样、chem_site 预测和正则项，对六种既有方法在两个系列上的损失和命中率进行 24 项复核。

query_trace 把每个目标母体的位点两两组成结构差向量。每个母体总权重相同，在其所有选项对间均分。每一步为候选双选面板 j 计算它和每个目标位点差的条件协方差，将平方按上述权重求和，再除以 j 的条件方差加 0.25。选增益最大的面板，更新条件协方差，直至用完预算。模型里的方差用于结构设计，数值的下降与实测选位损失的变化分别输出。

query_nearest 同样读取目标结构，在每一步最大化各目标位点差与已选面板的最高平方余弦相似度的加权增量，作为简单位点近邻对照。当增益数值归零，按既定 D-最优顺序补齐，记录补齐项数。其余方法沿用 B_15 的选样规则。每种策略选完全部面板后，用实测位点差校准同一模型。各子库仍只覆盖作者实际测量并进入冻结基准的选项。

两项主比较均在同一预算下进行，分别与 B_14 的 coverage 和同核上的 D-最优设计比较。查看两系列中 `primary=True` 的四行。每个系列的两项 d_regret 都小于 −1e-7 才计入 `lower_vs_both`。负值表示 query_trace 的实测首选损失更低。其余列给出命中率、骨架或子库等权差值、逐一移除测试子库后的范围和重复划分的胜出次数。选样顺序、逐母体及逐子库结果随本次运行保存。本轮结论适用于给定目标结构的回顾性校准，跨系列零样本选位沿用原有评价。

[B_16 的实际结果](results/query_design/README.md) 给出两个系列的平均损失、两项主对照和简单位点近邻对照。

## B_17 从 Kelly 向 Ly 三个母体迁移

将 GitHub ZIP 中的 `B_PAMPA` 合并到原 `D:\Research\cyclic-peptide-edits-main\B_PAMPA`，使用原来的 `runs`、`cache` 和 `data/raw`。PyCharm 右上角选择 **B_17_External_Transfer**，解释器为 `D:\anaconda\envs\cyc_b\python.exe`。手动配置用 `run_b.py`，形参 `external-transfer`，工作目录为 B_PAMPA。回传 `B_EXTERNAL_TRANSFER_OK ...`、`external_transfer.csv` 和 `external_parents.csv`。若报错，发异常末十行。

B_16 可以使用待测子库以外的同系列实测值。B_17 改为在 Kelly 中选 16 个双位点面板，向 Ly 的三个相关母体同时提供一笔 32 个变体测量的预算。固定 B_04 的 chem_site 模型作为校准前的预测，检查 Kelly 在该模型中全属测试集，重新对原 B_08 的六个选项作预测。有匹配的旧 B_08 目录时逐项复核旧预测。只使用已经通过单处主链编辑结构核对的 c、d 选项。三个母体共同决定取哪些校准样本。所有方法共享候选池、预测起点和固定残差核模型，B_16 的两种目标选样策略及所有对照沿用原实现。20 次重复只改变 Kelly 候选池抽样与平局顺序。

本次预设问题为目标选样能否同时胜过零校准的冻结模型和相同预算的 D-最优设计。另报近邻、位点覆盖、母体多样性和两种随机选样。脚本先逐次保存预测，再读发表的 −log₁₀Pe 数值并按更小更优评价。每个母体在每次模拟中出一个选择，预测平局按均匀选择的期望计分。主表先对重复取平均，再对三个母体等权；逐母体表另给实测差距及论文所列误差范围是否重叠。这三个母体出自同一篇已查阅的论文，属于回顾性外部案例，不等于三项独立研究。论文的点估计排序与实验误差分开解释。

原始结构文件位置及离线补取方式见 B_08。两个比较表的实验值分别取自 Ly 等的表 3 与表 4，完整原文与作者结构附件见[原文及 Supporting Information](https://doi.org/10.1021/acs.jmedchem.3c02162)。

## B_18 校准数据换一个来源，位点选择会怎样

把新版 GitHub ZIP 中的 `B_PAMPA` 合并到现有 `D:\Research\cyclic-peptide-edits-main\B_PAMPA`。保留旧 `runs`、`cache` 和 `data/raw`。用 PyCharm 在原工程选择 **B_18_Source_Swap**。若列表未刷新，复制 B_17 配置，保留解释器 `D:\anaconda\envs\cyc_b\python.exe`、脚本 `run_b.py` 和工作目录，形参改为 `source-swap`。只用本机 CPU，无需联网、训练或重跑之前的步骤。

先核对 B_16 留出子库的 16 个结果值，覆盖两个系列、四种选样方法各自的平均选位损失和命中率。另用相同的完整候选池与 query_trace 选样比较有无 chem_site 先验，结果见 `prior_ablation.csv`。这里的损失为同一母体上最优实测 log₁₀Pe 减去所选位点的实测值，越低越好。

主比较固定 Townsend 的 636 个母体与 Kelly 的 458 个母体，分别留出一个完整子库作为待测集合。每次给它提供两组可用校准数据，一组来自同系列其他子库，另一组来自另一研究。两组分别排除测试母体涉及的全部去 N-甲基骨架，每个可用骨架随机取一个双位点面板，再等量抽取到较小候选池的大小。每次选样可以看到待测结构，不使用待测结果。两组均从零先验开始，避免带入已在另一研究上训练的预测。沿用相同结构核和 0.25 岭参数。两研究的化学空间及测量协议仍可能不同。

主指标固定为 `query_trace`、16 个双位点面板（32 个变体测量），每个母体先平均 20 次抽样，母体等权。`source_swap.csv` 里 `primary=True` 的两行分别对应两个待测系列。`d_regret` 为同系列减另一系列，负值表示同系列校准的选位损失更小，`same_lower` 统计出现该方向的系列数。另报 4、8 个面板、近邻、D-最优及随机选样，轮流去掉一个子库的结果范围、骨架等权差值和结构核下的方差减少比例。方差减少只描述设计对待测结构的覆盖程度。此项为看到 B_17 后制定的回顾性诊断，20 次抽样共用同一批母体。

若本机留有 B_17 的 `runs/external-transfer_*/transfer_predictions.csv` 及同目录的 `summary.json`，程序还会检查复现的位点选择，输出 `ly_margins.csv`。分差取实测更好选项的预测值减另一选项的预测值。`mean_change` 为校准后分差相对冻结模型的变化，正值代表往实测排序的方向移动。分差仍为负时可能一直选错。缺少可核对的旧预测时显示 `ly=unavailable`，主比较照常输出。

回传 `B_SOURCE_SWAP_OK` 或 `B_SOURCE_SWAP_REVIEW` 整行、最新 `runs/source-swap_*` 内的 `source_swap.csv`、`prior_ablation.csv` 和有生成时的 `ly_margins.csv`。若为 REVIEW 加发 `b16_replay.csv`，若报错发异常末十行。

## B_19 一次完成来源互换和测量预算实验

更新原工程并保留 `runs`、`data` 和 `cache`。只运行 **B_19_Budget_Batch**，解释器使用 `D:\anaconda\envs\cyc_b\python.exe`，脚本为工程根目录下的 `run_b.py`，形参为 `budget-batch`。不要另开 B_18。需要既有 B 环境与仓库内归档表，无需新下载数据或重新训练。B_18 的结果在本次目录的 `source_swap` 中，B_19 的结果在本次目录顶层。回传 `B_BATCH_OK` 或 `B_BATCH_REVIEW` 和 `B_RETURN=` 指向的 `B_return.zip`。若没生成回传包，保留报错最后 15 行。

### 先固定问题

对新的一批环肽母体，若只能额外测少数变体，如何决定先测哪些参照，才能减少选错主链 N-甲基化位点的代价？在目标本身也能直接测时，校准参照能否更省？以下方案在获得本次结果前固定。它沿用了既往分析过的两个系列，属于回顾性比较。

- 每个目标母体只在有实测的位点中选一个。选位损失为该母体的最佳实测 log₁₀Pe 减所选值，越低越好。预测并列沿用均匀分摊规则。初始分数用归档的跨系列 chem_site 预测。
- `single` 每次拿出一个完整子库，重现 B_16。主场景 `shared` 按母体数由多到少将完整子库分配给当前最小的组，每个系列形成 5 组，依次留出一组。每组只花一笔预算。同一批目标在所有方法间固定。排除所有涉及待测去甲基化骨架的参照，每个剩余骨架随机抽取一个双位点面板。
- **一个预算单位指一个变体的测量**。每笔上限为 2、4、8、16、32 个变体。测一个参照面板花 2 个单位，使用两个变体的通透性差。历史母体值、已有建模成本和周转时间均不计费。该模拟无法替代前瞻验证。
- 主比较固定在 `shared` 每组 16 个变体，即 8 对参照。每个系列分别考察 `adaptive_kg` 相对 `query_trace` 和 `query_nearest` 的损失差。负值表示前者较低。`lower_both` 表示同时低于两个对照的系列数。另列使用 16 个变体对比原方法 32 个的结果。即使点估计更低，也不能直接宣称等效或节省一半成本。

### 十种策略与公平性

1. `adaptive_kg` 使用经典知识梯度的思想。候选参照面板 j 的一次新观测会同时改变多个待测母体的选位。对每个母体，计算更新后的最大预测分数的期望减去当前最大分数，再对母体取等权平均。所有位点共享同一个标准正态扰动，响应系数由与面板差的条件协方差除以面板差预测标准差给出。二选一用解析积分，多选一用 15 点 Gauss–Hermite 求积。按预期收益挑选下一对，选定后才读取其标签。
2. `static_kg` 沿用同一选样目标，规划时只更新协方差，所有分数均值保持冻结。选完后按各预算前缀重新估计分数。它可以一次下单，便于分辨多轮反馈的价值。
3. `adaptive_gap` 同样逐轮读取反馈，优先降低当前前两名预测接近时的分差方差。两种逐轮策略在每个预算点都与一次性矩阵求解交叉核对。
4. `query_trace`、`query_nearest`、`contrast_d_opt`、`random` 使用 B_16 的结构选样逻辑。以上七种方法均使用同一结构核、0.25 岭参数和同一可用池。核尺度只用于选样启发，未校准预测区间。
5. `frozen` 不追加测量。其余两种策略单列为允许直接测目标时的项目决策。`direct_margin` 先测冻结模型前两名最接近的母体，`direct_random` 随机排母体。给定上限时逐个测完一个母体的全部位点，若余量不足则跳过，逐档独立装入。已测完的母体直接采用实测最佳，其余沿用冻结模型。报告实际支出。这里假设历史测量可以无误差复用，不能将含已揭晓目标的命中率解释为未测泛化能力。

### 读表和恢复

- `primary.csv` 同时检查主比较、方法消融和不同预算的比较。`budget_curve.csv` 给出全部场景与预算，`practical.csv` 单列可直接测目标的对照。两个场景每笔覆盖的母体数不同，比较时核对总成本和每个母体摊到的测量数。
- `rescue_harm.csv` 以冻结模型为基线，分别看平均损失下降和上升的母体数以及收益、代价。命中增减采用重复平均后的分数，可含小数。先对每个母体平均 20 次抽样，再在母体间等权汇总。另报骨架与子库等权、逐组删去汇总以及损失最高的 10% 母体。20 次抽样只刻画策略随机性。
- `budget_replay.csv` 核对原 B_16 的四种对照、两个系列、两项指标。单次运行的完整选样次序、逐母体结果和支出账本仅保留在本机。B_18 整步成功后可复用，B_19 每个系列和场景每完成一次重复即写入缓存。同一配置重启时校验固定输入和版本。若某一步失败，另一部分仍会尝试完成。程序成功与研究假设是否成立分开报告。

### 相关方法

- [CycSite 的位点表示与家族内排序评估](https://doi.org/10.1186/s13321-026-01315-1)
- [CycDelta 的成对通透性预测](https://github.com/cyclontx/CycDelta)
- [Frazier 等的相关正态知识梯度](https://doi.org/10.1287/ijoc.1080.0314)
- [Fiez 等关于可测集合与决策集合分开的顺序设计](https://papers.nips.cc/paper/2019/hash/8ba6c657b03fc7c8dd4dff8e45defcd2-Abstract.html)


## B_20 和 B_21 一次运行

已有环境时，将 GitHub ZIP 中 B_PAMPA 的内容合并到原目录，保留 runs、cache、data。需要归档表 results/budget_comparison/ 及原有 results 下的冻结输入。无需重跑 B_19。用已有 cyc_b 解释器选 **B_20_Evidence_Batch**，或在 B_PAMPA 下运行 `python -X utf8 run_b.py evidence-batch --threads 2`。两项会依次执行，失败会单独记录。成功完成且文件与输入哈希吻合的步骤可在同一配置再次启动时复用。回传 `B_RETURN=` 指向的 B_return_20.zip。逐母体明细、抽样与购买账本留在 runs 下。OK 表示技术回放通过，科学结论需读表。

### B_20 同研究优势是否受结构覆盖影响

- 回放 B_18 的同研究与跨研究结果，两个来源各核对两种来源条件下的损失、命中率，共八项。
- 固定跨研究的 16 对支持面板，每对含两个位点。仅凭结构为每对匹配一个不同的同研究面板，使用最小代价分配。匹配特征记录各目标位点对的归一化核协方差，允许位点方向互换。检测联合方差削减比例之差和最近支持相似度的加权逐对绝对差，阈值均为 0.05。
- overlap_summary.csv 的主行要求同一子库全部 20 轮均达标。看纳入的母体数和子库数，再看同研究减跨研究的 d_regret。无重叠则 estimable=False，不放宽标准。其余范围均为探索性。即便匹配后还有差异，也不能据此归因于某个实验条件。
- overlap_signs.csv 保持结构和选样不变，在 128 套负对照中随机交换支持面板内的测量方向，每套对同一面板复用相同方向。分位数描述人为扰动，不作置信区间。overlap_balance.csv 记录各子库的覆盖情况。

### B_21 已测结果还能帮多少未测母体

沿用 B_19 共享预算的五个区组和 2、4、8、16、32 次测量上限。每个区组在读取任何目标测量值前选好要测的完整母体菜单。每个菜单的花费等于全部备选位点数。已购菜单的最优选项对每个方法都可见。对其他菜单，只能借用不同去甲基骨架的已购数据。没有合格供体时保持原预测。跨骨架限制用于校正这一步。

1. 主比较固定为预算 16，direct_margin，按冻结模型两个最优位点的预测差从小到大购买。比较复用实测偏差 reuse_residual 和只直接解答 direct_only。二者购买同一批菜单。主指标为剩余未测母体的平均损失差 delta_remaining，负值代表复用有利。先合计母体和重复，再除以未测母体出现总数。两来源分别报告。omit_min 和 omit_max 为依次去掉一个区组后的差值范围。
2. 对每个已测母体，使用正交零和对比消去均值。二选一时该对比为 [1, -1]。沿用结构核和 0.25 岭项。reuse_residual 在冻结的 chem_site 预测上加偏差校正。reuse_zero 在有异骨架供体时直接估计位点差。flat_donor 以供体均值替代各位点标签，仅保留先验收缩。vs_flat_remaining 评估真实位点方向相对于该对照的贡献。
3. direct_random 和 cover_gap 是辅助策略。后者按两个预测最佳位点的差距加权，逐步购买单位花费新增结构覆盖最大的母体。确定性方案复用相同计划。重复次数不等于独立样本数。
4. reuse_replay.csv 对两种旧购买规则逐来源、预算复核损失、命中率、已测比例、平均开销，共 80 项。reuse_summary.csv 同时列出实际花费、未测比例对应的平均人数、符合异骨架条件的比例和命中率。reuse_blocks.csv 给出区组结果。比较不同购买策略时只用全体母体的 regret 和 delta_all_vs_*，避免拿不同剩余子集直接对比。B_20 和 B_21 都是在读过 B_18、B_19 后设计的回顾性分析。


## B_22 至 B_24 结构覆盖选样复核

已运行 B_20 后，把最新 GitHub ZIP 中 B_PAMPA 的内容合并到原工程，同名文件覆盖，保留缓存。确认 results/support_reuse/B21_reuse_blocks.csv 存在。用原 cyc_b 解释器点击 **B_22_Coverage_Challenge**，或在 B_PAMPA 下运行 `python -X utf8 run_b.py coverage-challenge --threads 2`。计算使用仓库中的冻结数据和 CPU，不用新增环境。只回传 B_RETURN 指向的 B_return_22.zip 及完成行。

### 本轮问题与主比较

上轮按最小预测差选择母体的主分析一好一坏。结构覆盖加权的方案只在探索分析中同时改善两个来源。下面预先固定下一次分析口径。全部使用已测数据回顾性模拟。本批不据结果重新选择先验、预算和主对照。

- **B_22** 在每个区组给定 16 次单个位点测量上限。冻结上轮 cover_gap 的结构覆盖与预测差距权重。比较同一张购买清单上，使用已购母体的实测偏差校正和只直接解决已购母体。主指标是未购买母体的平均 regret 差。看 coverage_summary.csv 的 primary 行。差值为前者减后者，负值有利。
- **B_23** 购买的母体数、实付位点数、每种备选位点数的母体数量全部与 cover_gap 一致。主要对照 margin_matched 按最小预测差优先，双方使用同样的偏差校正，在全体母体上比较，包括已购母体。另列双方都未测的人群。random_matched 在相同大小内随机选购，quota_matched 还匹配子库组成，cover_uniform 保持前两名位点和结构覆盖，但移除预测差距权重，保留尺寸配额。读 coverage_equal_cost.csv。
- **B_24** 在同一张 cover_gap 购买清单上，对每个未测母体额外禁止来自同一子库的参照。对比完全不校正的冻结规则，仍然包括没有合格供体而回退的母体。另报与全部异骨架参照的差距、去标签方向对照、零先验等诊断。读 coverage_transfer.csv。这里测试的是同一研究内跨子库的信息复用。

### 如何解读

先用原分组复核 2 个来源 × 4 个上限 × 5 个区组 × 4 个模式 × 4 项指标，共 640 项。该原分组仅供回放。对每个研究另外随机排列完整子库，逐个分配到当前母体数最少的区组，平局随机。每轮五个区组，20 轮，每个母体每轮仅在一个区组出现。各组独立选购。任何未购目标都排除相同去甲基骨架的供体。每一策略先在不知道实验值时决定全部购买项，随后只把已购测量交给更新函数。4、8、32 次预算仅为敏感性分析。

每个来源分别汇报，主均值按合格的母体出现次数等权，附子库等权、骨架等权、命中率、改善及受损比例。lower_repeats 表示 20 次分组中有多少次平均损失更低。coverage_libraries.csv 中删一子库范围只去掉评价行，购买清单及预测不变。重复间共享同一批观测，不能充当 20 项独立研究。区间和方向计数仅作敏感性检查。新分组也不能替代外部数据。

每个研究每个划分完成即核对并保存文件摘要，使用同一版本重新运行可续接。逐母体结果在 cache/coverage_challenge 中，逐轮表及购买账本留在本机运行目录。B_BATCH_OK 表示回放和计算完成，效果还需看比较结果。


## B_25 至 B_27 · 独立分子成本与选样比较

在本项目目录使用 cyc_b，点 **B_25_Entity_Audit**，等价于 `python -X utf8 run_b.py audit-batch --threads 2`。已有冻结文件，主分析无需重新训练。保留整个 results/coverage_challenge 归档目录。两项主计算独立记录异常。回传 B_RETURN 指向的 B_return_25.zip 及 B_BATCH 状态行即可。

### 两项主计算

- B_25 重新构建上批 20 次布局、每次 5 个独立预算区组。先核对三项比较在两个研究集上的 42 个数值。对每一购买策略统计测量条目、独立变体 ID、独立含立体信息分子图、方案与分子图的组合数。计算以每个预算区组为单位。原子映射号移除，保留记录中的电荷与立体信息。相同分子图并不保证不同方案下的测量可互换。
- 主要敏感性分析在同一对策略均未购买的母体中，排除任一候选变体按 ID 或分子图出现在任一策略已购清单的情形。看 entity_effects.csv 的 no_purchased_variant 行。graph_disjoint 进一步排除母体交叉、相同母体和在其他系列记录过的分子图，属于探索检查。该分析改变了被评价的人群，与包含已购母体的总决策收益分开解释。
- B_26 在每个区组只允许每个策略选八个不同骨架的双选项母体，实付 16 个独立变体，所有母体仍进入总收益评价。选样前可见区组结构和冻结预测。主比较为 cover_gap_binary 与 query_trace_binary 的全体平均 regret 之差，负值有利于前者。另报告共同未购、共同未购且变体无交叉两个子集。并列出最近邻覆盖、D 最优、母体多样性、分差、随机、均匀覆盖对照。任一区组预算条件不成立会给出 REVIEW 和可行性表，不降低要求或选择性删除区组。
- B_25、B_26 使用同一批历史数据。重复布局只表示对划分的敏感性。不能将它们用于声称获得了 20 组独立外部验证。OK 表示计算通过，不指定胜方。

### 可选的外部来源核查

B_27 尝试从 PMC 或出版社获取 [Mata 等人的论文附件](https://pmc.ncbi.nlm.nih.gov/articles/PMC13243568/)，保存在 data/raw/mata_2026/。两个原名分别是 41467_2026_71641_MOESM1_ESM.pdf 和 41467_2026_71641_MOESM4_ESM.xlsx。原件留在本地。回传包只附检查记录、工作表和关键词位置索引。没有用实测数值选面板。需进一步人工核实母体、单点改造及测量协议，当前 validated_panels 固定为 0。附件不可用时 B_27 单独标记 REVIEW，不影响 B_25 和 B_26 的汇总状态。完全离线可用 `python -X utf8 run_b.py audit-batch --threads 2 --offline`。


## B_28 至 B_31 · 分开选样池与评估子库

将最新 ZIP 中的 B_PAMPA 合并到原目录，保留 results、cache、runs 和 data。使用原 cyc_b 解释器点 **B_28_Heldout**，等价于 `python -X utf8 run_b.py heldout-batch --threads 2`。只需 CPU。加 `--offline` 可跳过外部附件。启动器在分析完成后打印 B_BATCH 状态和 B_RETURN 路径。回传 B_return_28.zip。保留更大的本地逐母体表供后续分析。

### 评估目标

- B_28 在 Townsend、Kelly 内分别做 20 次整子库五折划分。每次一个完整折作测试，其余四折作为可购买池。对当前折先排除与测试母体共享骨架、分子 ID 或含立体信息分子图的购买候选。每折单独给预算。测试结构和冻结预测可见，测试实测值只用于回顾评价。8 种策略限定每次选二选项母体，各自选 2、4、8 个不同骨架，分别用 4、8、16 个独立变体。cold 不追加测量。
- 主指标为 16 个变体下 cover_gap_binary 减 query_trace_binary 的测试折平均 regret。两个研究集分开报告。所有方法使用同一批未测母体。负值有利于前者。其余预算、命中率及对照只作补充。全体方法的表现见 cluster_curves.csv。方案在这两个研究集上经历过开发，不能把再次划分写成独立外部验证。
- B_29 先在每个母体内平均 20 次结果，再按测试子库整体有放回重抽 5,000 次，另按骨架重抽。查看 cluster_effects.csv 主比较的 regret、重加权区间及逐组剔除范围。区间只反映给定预测时更换评估群体权重的波动，未包含重新训练、共享已购信息和方法选择带来的不确定性。cluster_strata.csv 单列二选项与多选项母体，另看 regret 至少为 log10(2) 的比例差。
- B_31 对主比较双方各自已选的 8 对数据，枚举 256 种保留或交换一对实测值的方式。原方向逐母体重放通过后比较真实、交换平均、全部反向、每对取平、无新增测量。看 direction_summary.csv。方向扰动只检验方法如何使用实测信息，不提供统计显著性。
- B_30 放在最后尝试。优先验证本地缓存，再试欧洲 PMC、NIH 和出版社。附件原件只留在本地。失败会单独标记 B30=REVIEW。下载成功也只代表附件可用，面板资格仍须核实。两条路径和文件名见上一节。

若 B_28 的购买池无法满足预定预算，保留可行性表并停止依赖它的比较。请照常回传压缩包。B_25 至 B_26 已完成的结果说明在 [identity_audit](results/identity_audit/README.md)。


## B_32 至 B_35 · 先选哪两个位点，再测哪一对

本批在原环境中运行。将压缩包内的 B_PAMPA 内容合并入原工程，包含 .run 和 results/heldout_transfer。保留旧 runs、cache、data 和 results 目录。在 PyCharm 中选 B_32_Decision，或在 B_PAMPA 下运行以下命令。

~~~bat
python -X utf8 run_b.py decision-batch --threads 2
~~~

本批完全离线。已完成旧版 B_28 至 B_31 的机器直接启动。B_32 和 B_33 使用原研究的冻结模型输入以及随仓库发布的 [B28 归档](results/heldout_transfer/README.md)。大表留在本地。B_RETURN 指向 B_return_32.zip，状态 REVIEW 时仍保留已完成的报告。

- B_32 对原来 1,094 个母体沿用两研究各 20 次整子库五折划分，共 200 个测试折。按折设置 4、8、16 个变体的嵌套预算。先核对历史 288 个汇总量。主比较是各研究 16 个变体下 kg_adaptive 减 kg_fixed 的母体平均损失差，负值有利于逐对更新。主表为 kg_summary.csv，另看 kg_curves、kg_overlap、kg_clusters 和 kg_replay。
- 两组首对相同，均用同一个预测器和结构核。选样采用[相关正态知识梯度](https://people.orie.cornell.edu/pfrazier/pub/CorrelatedKG.pdf)，计算下一对观测对各测试母体最佳位点预测值的平均预期增益。固定组按观测等于条件期望预排八对，逐对组只在选定后读取该对实测差值，用它更新下一步。最终两组均使用所购真实标签评估。固定组是一种具体预排方案。结构核与正则尺度是设计假设，未经测量噪声校准。
- B_33 在相同折和预算下重放原随机对照，新增 32 组随机选样。random_summary.csv 和 random_repeats.csv 衡量随机选样本身的波动。重复划分与随机种子都不增加独立研究数。B_32 或 B_33 的 OK 表示重放与报告完整，与哪组胜出无关。
- B_34、B_35 在 data/raw/mata_2026 只读核对前一批已下载附件的校验值、表头、行结构及编号线索。无本地附件或 PDF 无法定位时，单项标记 REVIEW，B 的总状态由 B_32 和 B_33 决定。未使用这些附件的测定值做选样或评估。须独立确认母体、编辑和测量条件后才能纳入外部验证。

## B_36 至 B_40 · 新增测量何时应该改变选位

合并 ZIP 中 B_PAMPA 内的全部文件，保留原工程和本地数据，特别是 .run、data、cache、runs、results 和新版 results/decision_transfer。用原 cyc_b 解释器运行 B_36_Switch。等价命令如下。

~~~bat
python -X utf8 run_b.py switch-batch --threads 2
~~~

这批完全离线。回传 B_RETURN 指向的 B_return_36.zip。B_BATCH 的主计算状态由 B36、B37 和 B38 决定。B_EXTERNAL_AUDIT 独立显示 B39 和 B40 的状态。外部检查完成只代表可以进一步复核来源，不能据此增加验证样本数。可直接查阅[上一批归档](results/decision_transfer/README.md)。

### 预先固定的比较

- B36 沿用 B28 的整子库划分和隔离规则。在每个研究的 20 次五折划分上，固定 4、8、16 个变体的预算。主比较是 16 个变体下预先用 query_trace_binary 选择八对，再比较是否采用逐对删除检查。若删除任意一对后，更新模型的最高分位点集合始终保持相同，接受更新。否则退回未校准选择。两组使用完全相同的测量。主差值为检查后减全量更新的平均选位损失，负值有利于检查后策略。在得到测试标签之前确定所有选择。原始梯度选样依赖历史观测，本轮选择只用事先排定的顺序。
- 除 Trace 外，另报近邻、差距加权覆盖和旧随机顺序。覆盖度不同的情况下，同时报告原始模型、半量修正和完整修正。先在 switch_replay.csv 核对 144 个历史量，查看 switch_summary.csv。该问题由此前两研究的结果启发，属于探索性分析。
- B37 的 guard_changes.csv 分开记录未改判、接受改判和拒绝改判的次数、收益与损失。对每一折都另做两项对照，接受完全相同数量的改判，按随机或模型前两名分差选择。对随机选择及边界并列取期望。guard_effects.csv 和 guard_clusters.csv 报告差值。先在母体内对重复划分取平均，再做子库或骨架的条件重加权。两倍量级的损失以 log10(2) 为阈值。
- B38 分别对 Trace、近邻、差距加权覆盖的八对测量枚举 256 个子集，比较原顺序前 k 对与同样数量随机子集，记录每一对的 Shapley 贡献。正值表示平均损失减少。subset_curves.csv、subset_roles.csv 和 subset_folds.csv 只用于事后分析。子集的范围是已经选出的八对，不能据此事后剔除不利测量重报主结果。
- B39 在已校验的 [Mata 等论文](https://doi.org/10.1038/s41467-026-71641-3)工作簿中核对第 12 张表及其他标有 PAMPA 的位置。第 25 张表含时间列，S5–S23 标识本身无法确认 PAMPA 终点。上批 B35 的 PDF 定位仍待人工核实。本步只读取表格布局和限定的标识信息。
- B40 根据 [Thorpe 等论文](https://doi.org/10.1039/D4SC02758B) 图中的主链标记重建两组暂定全酰胺环。逐一检查 4.5 至 4.3/4.4、5.5 至 5.3/5.4 的单点编辑、旋转等价性、原始快照和旧配对集重叠。需要 B_01 等早期步骤的 data/processed/pampa.csv。两个母体按同一骨架家族处理。测量值未引入代码，立体化学和独立性仍需确认。

## B_41 至 B_44 · 固定测量后，初始模型还有多少贡献

保留已有工程的 cache/weights、results 和 runs，合并新版 B_PAMPA，使用 cyc_b 运行 B_41_Reference。也可以在该目录运行以下命令。

    python -X utf8 run_b.py reference-batch --threads 2

CPU 运行，依赖已下载的编码器及归档权重。回传 B_RETURN 指向的 B_return_41.zip。无需重做 B36。见[上轮结果](results/switch_review/README.md)。

- B41 根据 B40 的结构重建记录，用冻结的四个 B04 模型预测四条编辑。若本地保留 B12 的拟合结果，另列排序分数。等价原子映射复核另报状态。
- B44 先完成两种基于结构的选样顺序，再按 4、8、16 个变体的预算读取 Kelly 已有测量。两个母体共享同一采购顺序。主比较采用 16 个变体。
- B42 在以上预测存盘后读取 Thorpe 等人表 1 的 log Papp。按母体分别比较两个独立产物的选择损失。近似平局另标。两组共享一个骨架，限于回顾性案例。预测前已查阅文献，不称为前瞻盲测。
- B43 独立运行。按 B36 的 20 次五折划分，在两项研究中用相同的测量对更新四种初始评分。主比较用 query_trace_binary 与 16 个变体，报告相对各自更新前、更新后的零先验以及两者变化量之差。先复核 108 个归档值。B43 用留系列预测，与案例中的 B04 模型来源不同。

四个分项都完成才会显示 B_BATCH_OK。B41 可选诊断缺失时单独显示 REVIEW。保留回传包内的 errors.txt 便于排查。

## B_45 至 B_49 · 测量和模型分别贡献了什么

保留现有的 runs、cache/weights、results 和 data。将新版本合并到 B_PAMPA。使用 cyc_b 运行 B_45_Diagnostics 或执行以下命令。

    python -X utf8 run_b.py diagnostic-batch --threads 2

采用 CPU。B49 需要此前 B41 已使用的本地编码器及权重。五项独立执行，出错保留其他报告。回传 B_RETURN 显示的 B_return_45.zip。参见[前一批归档](results/reference_review/README.md)。

1. B45 保留八对选样和结构，初始评分全为零。比较真实差值、全部 256 种方向组合的平均损失、反向、仅保留正负号和无测量。方向枚举只作诊断。
2. B46 是本批主比较。固定零初始评分和更新方法，在每个测试折使用 16 个变体。比较 Trace 与 32 次随机选样的平均损失。随机组每次单独选位后再平均损失。8 个变体与随机 16 个变体的比较属于探索性分析。不能以无显著差异断言等效。
3. B47 固定完整结构核的购买清单，同样从零分开始，比较八种结构表示或尺度。主对照为产物半径 3 的 Morgan 计数指纹余弦相似度。保留子结构差分、位点环境及移除母体调节的结果。只改变更新方法。
4. B48 在固定的 16 个测量值下计算使第一名不再严格领先的最小单分子扰动上界。并列选择记为不稳定。各半径均为假设情景，不能解释成实验室测量误差。
5. B49 逐个核对 1,103 个母体和两个关联文献案例的等价映射。只在存在多种映射的面板中重新计算四种 B04 评分。每种产物计一次，分别报告默认映射、等权平均与全部映射下的选择范围。训练、选轮、测试和文献案例分列，不使用实测通透性选择映射。

B45 至 B48 沿用 B43 的两套研究和子库划分，重放旧结果后再解释新比较。选位损失越低越好。重抽样区间反映固定划分与预测下的群体权重变化，无法替代新研究的独立验证。

## B50 至 B53 定向选样的贡献

在 B_PAMPA 内保留已有的 runs、cache、data 和 results。用 cyc_b 运行 PyCharm 配置 B_50_Transfer，或者在同一目录执行

    python -X utf8 run_b.py evidence-check --threads 2

本批在 CPU 上执行。B51 和 B53 读取[上一批预算对照表](results/diagnostic_review/budget_effects.csv)。B52 需要 B08 的 data/raw/ly2024_smiles.csv 和已有的 Thorpe 文件。缺少 Ly 文件时保留 Thorpe 的结果，并在 zero_status.json 中说明原因。可参照 B08 恢复原文件。四项独立执行。回传 B_RETURN 指向的 B_return_50.zip。逐母体预测和选样明细保留在本地。

- B50 固定相同的供体池，给每组测试母体各选 8 对。比较按本组与另一组结构选样的平均损失。还能检查两份清单究竟差多少。
- B51 读取相同的采购顺序，按 2、4、6、8、10、12、14、16 个测量值回放，等权汇总各档损失差，并对相对随机 16 的整条曲线报告同时区间。
- B52 分开报告两个来源对 Ly 和 Thorpe 既有样例的迁移，检查原子映射。案例已被查看过，保留探索性定位。
- B53 每次从供体和测试端移除一个子库，再按原先规则选样，记录全部可行结果与缺失原因。

各项口径和前一轮结果见[诊断记录](results/diagnostic_review/README.md)。运行成功仅表示报告齐全且内部核对通过。

## B55 位点选择的测量设计

保留现有 data、results、cache 和 runs。使用 cyc_b 在 PyCharm 运行 B_55_Choice，或在 B_PAMPA 下执行

    python -X utf8 run_b.py choice-experiment --threads 2

B54 先在本机做数学和实现检查。B55 锁定 200 折的购买顺序。B56 复核 B51 中四种方法的 192 个参考值。B57 分别比较 Townsend 和 Kelly 的八档平均选错损失。主方法相对 D-opt 的差为负代表改善。仅在两项研究都符合[预先写定的规则](CHOICE_DESIGN.md)时，才显示 provisional_support=True。旧研究仍是方法开发数据。

B58 检索 ChEMBL，B59 核查 CycDelta 两个结构清单，B60 检查非肽和半肽大环，B61 对符合结构初筛的 ChEMBL 候选锁定两套供体库的选择结果。B59 至 B61 用到 B11 的 LiteFold 镜像，缺失时尝试补取。网络中断保留 cache。仅跑内部比较可加 --offline。外部来源仍需核对，validated_external=0 是本次主动保留的盲态。

B_PRIMARY 分开显示内部计算状态、主比较结果和查找状态。B_BATCH_REVIEW 可能只涉及外部查找。无需先重跑。请保留 runs 下的新目录，只回传 B_RETURN 所指的 B_return_55.zip。逐母体损失、完整结构、购买顺序和未揭盲预测留在本地。

## B62 在 D-opt 附近做有约束的换样

保留已有 runs、results、cache 和 data。用 cyc_b 在 PyCharm 运行 B_62_Exchange，也可在 B_PAMPA 运行

    python -X utf8 run_b.py exchange-experiment --threads 2

B62 在本地检查公式。B63 优先复用上一轮 choice-experiment 目录中哈希一致的 choice_orders_local.json，没有时只重建旧选样顺序。B64 核对 B57 的 192 项历史对照，同时比较原始及换样优化后的 D-opt。详见[比较方案](TARGET_EXCHANGE.md)。即使执行成功，也要看 internal_support 才知道新规则是否达到内部标准。

B65 复核 L’Exact 等人的六个半肽大环面板，锁定预测并保留真实结果。B66 检索 2022 年及以前的研究。B67 仅在找到可以复核的显式母体时锁定历史数据预测。网络中断可保留缓存。同一研究中的面板不能视为独立验证集。追加 --offline 可只运行 B62 至 B64。

回传 B_PRIMARY、B_EXTERNAL 和 B_RETURN 指向的 B_return_62.zip。请将完整的选样记录、预测与缓存保留在本机。


## B68 用另一项研究的历史得失选择测量顺序

在已有的 cyc_b 里运行 B_68_Policy，或在 B_PAMPA 运行

    python -X utf8 run_b.py policy-experiment --threads 2

请保留原 runs、data、results 和 cache。B68 从 B63 复用已固定的结构顺序，缺少时只重建结构顺序。B69 重建历史换样的得失。B70 在两个研究间交叉学习并固定新顺序。B71 核对 B64 的 192 项对照，分别报告双基线比较和三项对照。B72 独立查找尚未用过的研究，仅获取标识和结构，网络中断会保留缓存。追加 --offline 仅执行 B68 至 B71。

回传 B_PRIMARY、B_EXTERNAL 和 B_RETURN 指向的 B_return_68.zip。完整特征、历史训练样本、逐母体结果和未公开的结构留在本地。详见[方案与判据](POLICY_DESIGN.md)和[上一批结果](results/exchange_review/README.md)。

## B73 在相同分子数下比较测量方案

这是在已完成 B68 的本机继续运行的增量实验。保留 runs、cache、data、results，尤其是 runs/policy-experiment_* 目录中的 policy_plans_local.json、features_local 子目录和 B_return_68.zip。绑定 cyc_b 后在 PyCharm 运行 B_73_Panels，或在 B_PAMPA 下执行

    python -X utf8 run_b.py panel-experiment --threads 2

B74 检查多位点比较与矩阵计算，B75 在读取本方向评分前固定所有采购顺序，B76 复核 192 项历史对照。用相同预算比较原始两种 D-opt 和能够追加测量的 D-opt。internal_support 对应三种对照共六次比较，reuse_support 单独检查追加测量是否有帮助。B73 事后检查前轮 6,110 条方案，按折比较可改进空间和实际选样损失。为防止其结果影响本轮设计，B73 排在新方案锁定之后。

B77 仅检查文献工作簿的元数据和少量表头词。B78 通过 Europe PMC 检索候选文献并查重。检索中断报告 lookup=REVIEW，核心结果另行记录。追加 --offline 可跳过两项检索。保留原工作簿缓存，不对外分发。回传 B_PRIMARY 和 B_RETURN 指向的 B_return_73.zip。详见[测量设计与判据](PANEL_DESIGN.md)和[前轮报告](results/policy_review/README.md)。

## B79 先测两对，再一次选定后六对

从完成 B73 的同一台电脑继续，保留 runs、cache、results 和 data。尤其要保留 B68 的 policy-experiment_*、B73 的 panel-experiment_* 和 cache/inventory_77。使用 cyc_b，在 PyCharm 运行 B_79_Pilot，也可在 B_PAMPA 下运行

    python -X utf8 run_b.py pilot-experiment --threads 2

B79 检查公式。B80 在原有 6,110 个方案内选择与两对试测相符的后续方案。B81 逐项核对 192 个旧对照，并比较两种原始 D-opt。B82 只在评分后分析固定试测的代价。internal_support 检查主比较，feedback_support 单独检查试测反馈是否胜过不看反馈和改变反馈方向的版本。两项研究均为开发数据。

B83–B85 单独检查旧工作簿编号、85 条文献线索的附件清单和可读结构列。外部数据查找需要联网，追加 --offline 可跳过。lookup=REVIEW 时保留现有回传包，先看 core、audit 和外部记录。B85 只报告结构筛查结果，无法确认独立验证成功。

回传 B_PRIMARY 和 B_RETURN 指向的 B_return_79.zip。参见[比较方案](PILOT_DESIGN.md)和[上一轮结果](results/panel_review/README.md)。

## B86 学习参照位点的作用，同时优化八档预算

在完成 B79 的原工程中保留 runs、cache、data、results。需要 runs/pilot-experiment_*/pilot_plans_local.json 和 cache/inventory_77。使用 cyc_b，在 PyCharm 中运行 B_86_Transport，或在 B_PAMPA 运行

    python -X utf8 run_b.py transport-experiment --threads 2

B86 在本地核查搜索算法。B87 只用另一项研究的历史实测差值学习位点间的关系。B88 在每折固定所有预算下的购买顺序。B89 复核 192 个旧值，再比较十种方案。internal_support 检查能否超过原始两种 D-opt，stronger_support 检查相同候选名单下的两个强化对照，transfer_support 单独检查对结构方法和随机翻转训练方向的优势。B92 在评分后检查首对测量的预测排序。

B90 对三个旧附件重试与复核，B91 分开读取同一列的两个肽编号区段。外部资料查找需要联网，追加 --offline 可跳过两项。lookup=REVIEW 时请看 core 和 audit，无需立即重跑。回传末尾的 B_PRIMARY 以及 B_RETURN 指向的 B_return_86.zip。详见[方案与判据](TRANSPORT_DESIGN.md)和[上轮报告](results/pilot_review/README.md)。

## B93 固定第一对测量，再比较后续七步

保留 RP86 原目录中的 runs、cache、data、results。需要 runs/transport-experiment_*/ 下的 transport_plans_local.json、moment_training.csv、moment_status.json 和两份 *_moments_local.npz。只有上次回传 ZIP 无法恢复这些本地文件。使用 cyc_b，在 PyCharm 运行 B_93_Path 或在 B_PAMPA 运行

    python -X utf8 run_b.py path-experiment --threads 2

B93 在本机用小例子核对两阶段搜索。B94 复用上轮模型输出并锁定顺序。B95 复核 192 个历史值，比较十种策略。B96 检查第一对测量是否集中在少数参照上。B97 只联网复核上次未能读完的工作簿，单独运行 B 时可用 --offline 跳过。

B_PRIMARY 的 passed 表示通过完整判据的比较数，4/4 才达到内部标准。lookup 单独说明工作簿处理状态。无论是否通过，请保留 B_RETURN 指向的 B_return_93.zip。见[设计与比较判据](PATH_DESIGN.md)及[上轮结果](results/transport_review/README.md)。
