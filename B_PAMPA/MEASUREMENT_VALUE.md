# 已有分子排序，哪些测量值得付费？

[英文研究稿，19 页](manuscript/Measurement_Value.pdf) · [共享参照理论，6 页](manuscript/shared_minimax.pdf) · [主稿源码](manuscript/value.tex) · [五幅图的绘图代码](manuscript/draw_value.py) · [复算方法](#replay)

一组候选只能测一部分时，怎样利用已有读数改进首选？先保留未测候选原有的入选概率。若某个已测候选的误差区间上界低于另一候选的下界，就把前者的概率移到下界最高的候选。只要各区间同时覆盖真值，这条规则可保证每组的期望表现至少与原选择相同。在未测值没有上下限的模型下，它还把可以保证的改善量推到了最大。若区间重叠，可保证的改善量有时为零。

选择要测的候选是另一个问题。主稿给出预期改善的上下界、二选一时的精确结果和多个候选组共用测量时的预算分配算法。算法精确优化给定的下界，实际效果还取决于规划时的分布假设。实测结果支持用好部分读数，购买顺序的优劣则随数据来源和预算改变。

## 直接证据

首选损失是组内最优值与推荐值之间的期望差，越低越好。PAMPA 用 log₁₀ 通透性。FreeSolv 用水合自由能，单位为 kcal/mol。各行的任务、初始信息和预算不同。

| 数据与问题 | 对照 → 更新后的平均损失 | 解读 |
|---|---:|---|
| Townsend，636 组，固定 597 个读数 | 0.066651 → 0.052060 | 在完全相同的半预算测量中，利用未测全的组 |
| Kelly，458 组，固定 386 个读数 | 0.081004 → 0.073614 | 两项均为开发数据回放 |
| 八个历史团队，目标和参考同价，八档预算等权 | 0.039355 → 0.013200 | 从免费历史预测到有保护的直接测量。简单的暴露度规则达到 0.013044 |
| 新增六个 PAMPA 来源，16 组同分子式候选，按来源分别分配预算 | 0.242141 → 0.099944 | 共测 14/40 个候选。覆盖规则为 0.096333，暴露度规则为 0.098555 |
| 同一批 40 个候选合用 10 次测量 | 0.242141 → 0.036864 | 与暴露度规则持平。分散预算与合用预算允许的购买方式不同 |
| FreeSolv，125 组，读取 96/385 个实验值 | 0.14876 → 0.07376 | 事后加入的近分候选规则为 0.07672。两者差值的配对重抽样区间跨零 |

[固定购买的比较](results/value/scale/SCALE_RESULTS.md) · [原始数据表](results/value/scale/partial_curves.csv) · [八团队数据](results/value/protected/summary.csv) · [六来源数据](results/value/formula/results/quarter.csv) · [FreeSolv](results/value/freesolv/FREESOLV_RESULTS.md)

## 五项论证

1. **同一预算可以买什么。** [联合分配方案](results/value/BUDGET_PROTOCOL.md)把不增加测量、只买参考对、直接测候选和混合购买放到同一预算下。两类读数同价时，历史 64 个团队与预算组合中有 50 个可以直接测完全部目标。[公开收费表](results/value/external/pricing.md)给出单向 PAMPA 校外每种化合物 800 元。样品已备好、按团队平均损失不超过 0.02 的情景下，[实测档位中的最低平均费用](results/value/precision/README.md)分别为直接模型更新 2,600 元和保护性更新 3,100 元。原参照顺序最低为 0.021146。改用 0.03 门槛，原参照顺序在 1,600 元时就能达标。全流程成本、实际节省仍缺合成、失败、复测和账单记录。
2. **最小预算能否复现。** [共享扰动分析](results/value/robust/UNCERTAINTY.md)让同一读数在参考和目标中的改动保持一致。只交换相差 0.02 的 Thorpe 两个均值，首档损失从 0.021146 升为 0.146354，两种 D-opt 约为 0.09660。八档平均仍占优。46 个读数允许协同变化时，两种比较都可在约 0.010021 的最大逐项扰动下翻转。这是敏感度，未给出实际翻转概率。[跨报告重复读数](results/value/external/README.md)和 [Cooper 原始记录](results/value/formula/results/cooper.json)提供了实测变异信息。后者的 34 个有效孔覆盖 12 个化合物，五组中只有一组有两次全组可比实验。
3. **外部证据覆盖什么。** [六来源筛选与去重](results/value/FORMULA_RESULTS.md)排除了与旧数据重合的结构键及署名或发明人键。Wang 与历史 Golosov 有共同机构。六来源研究的是同分子式大环候选，原问题要求同一母体的单个位点编辑。新增数据支持更广选择任务的回顾性检验。原任务仍缺尚未用过的独立团队、多个新骨架及预先封存结果的盲测。[其他候选资料筛查](results/value/other/README.md)记录了未入选的线索。
4. **从证明到可执行决策。** 主稿定理 1 处理读数到手后的更新，定理 2 处理购买前的下界。在给定规划分布下，若每组至多有 m 个候选（m ≥ 2），优化下界所得方案的预期保证改善量至少为最优值的 1/(m−1)。共享产物只付费一次。另一个[共享随机参考定理](SHARED_MINIMAX.md)在已知范数界下给出多个决策共用一次随机参考的充分条件，12 个几何实例通过检验，经验损失未赢两种 D-opt。[两阶段程序](SEALED_POLICY.md)可先生成并锁定购买计划，再单独读取结果。
5. **强对照是否改变结论。** 在[旧八团队的参考限定比较](results/value/baselines/BASELINES.md)中，原方法为 0.080625，贪心及交换 D-opt 为 0.107943 和 0.108099，新增最优嵌套 G 对照为 0.093546。允许[免费历史预测](results/value/prior/PRIOR_RESULTS.md)后可降至 0.039355。[六来源的参考顺序](results/value/formula_ref/FORMULA_REF_RESULTS.md)去掉位点专属加分，采用同一结构核。全部 96 个来源、半径和预算组合的参考选择完全一致。另见[相同先验与合并预算](results/value/matched/README.md)、[AMLB](results/value/amlb/AMLB_RESULTS.md) 和 [CPMP](results/value/cpmp/CPMP_RESULTS.md)。没有一项购买策略在全部任务占优。

## 数据和复核顺序

[FreeSolv 方案](https://github.com/DCarchimonde/cyclic-peptide-edits/commit/8c63befe4ceed19d6ee0e401fb8f9e6effb9c95d)和[六来源决策与参考顺序](https://github.com/DCarchimonde/cyclic-peptide-edits/commit/a7f030ffe62b9cc0352f1dd1ddb2d9c3b84bc309)对应本轮评分前保存的 Git 对象。所有变更在整批复核后一起更新到主分支。公开数据库已有既往筛查记录，内部冻结流程只界定本次分析顺序。预设、探索性和事后分析分别见各项方案及主稿。

<a id="replay"></a>
## Replay

Run commands from B_PAMPA. The archive contains the analysis code, logs, selected identifiers, hashes and derived results. Source releases remain with their publishers. Use Python 3.12 and [the pinned environment](requirements-reference.txt). Use a fresh output directory for each run. Leave Python assertions enabled.

~~~sh
python -m pip install -r requirements-reference.txt
python scripts/replay_value.py
python scripts/verify_value_paper.py
python scripts/verify_shared_minimax.py --out results/shared_minimax
python -m unittest discover -s tests -p test_sealed_policy.py
~~~

The first check verifies [value.sha256](value.sha256) after normalizing CRLF in text files. The [paper checks](results/value/paper_checks.json) cover the two tables, 22 selected estimates, five vector graphics and PDF pagination. For a numerical replay restore the six public input files following [EXTERNAL_VALIDATION.md](EXTERNAL_VALIDATION.md#reproduction) and check the historical hashes. Keep the existing reviewed results and [frontier records](DECISION_FRONTIER.md) in place. The download flag on the first command below fetches additional transfer archives. If a live data release changes, compare its digest before interpreting any difference.

~~~sh
python scripts/replay_value.py --run runs/value_01 --download --workers 3
python scripts/replay_formula.py --out runs/isomers_01
python scripts/formula_cooper.py --download --manifest results/value/formula/frozen/manifest.csv --out runs/isomers_01/cooper.json
python scripts/value_precision.py --out runs/precision_01
~~~

[Value replay](results/value/replay.log) reproduced 70 archived output files. [Formula replay](results/value/formula_replay.log) checks six frozen files before extracting outcomes and verifies 29 files in total. Cooper repeat extraction is separate. Optional literature audits have their own input instructions in the directories linked above. Numerical solvers and different RDKit versions can change serialized outputs.

To redraw and typeset the manuscripts use a TeX distribution with pdfLaTeX and BibTeX. Compile in a copy to preserve the archived PDF hashes.

~~~sh
cd manuscript
python draw_value.py
pdflatex value.tex
bibtex value
pdflatex value.tex
pdflatex value.tex
pdflatex shared_minimax.tex
pdflatex shared_minimax.tex
~~~
