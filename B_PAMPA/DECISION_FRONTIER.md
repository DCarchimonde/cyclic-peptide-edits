# 参考测量何时能改善选择

[英文方法稿 · 15 页](manuscript/Reference_Selection_Frontier.pdf) · [原始分配研究](manuscript/Reference_Selection_External.pdf) · [本轮复算记录](results/frontier/replay.log) · [复算入口](scripts/replay_frontier.py)

同一母体有多个可比较的单次 N-甲基化产物。已发表的其他系列可以提供少量参考差值。我们把问题拆为两步，先按结构决定读取哪些参考，再根据已知差值选择一项。最终损失为实测最优选项的 log₁₀ 通透性减去所选项的期望值，单位为 log₁₀(cm/s)。值越低越好。所有随机选择均按概率求期望。

## 实测结果

下表使用同一指纹预测器和相同预算。先平均 1 至 8 对参考的各前缀，再依次对同一骨架内的菜单、来源内的骨架、团队内的来源和团队等权平均。

| 参考来源和目标 | 原方法 | 贪心 D-opt | 交换 D-opt | 不测量、等概率选 |
|---|---:|---:|---:|---:|
| 逐一留出八团队 | 0.080625 | 0.107943 | 0.108099 | 0.122978 |
| 按发表日首次出现，两团队均值 | 0.217500 | 0.385000 | 0.385000 | 0.223125 |
| 其中 Golosov | 0.218750 | 0.500000 | 0.500000 | 0.250000 |
| 其中 Thorpe | 0.216250 | 0.270000 | 0.270000 | 0.196250 |
| 截至 2020 年末 | 0.301406 | 0.434688 | 0.434688 | 0.223125 |
| 截至 2021 年末 | 0.274375 | 0.230625 | 0.230625 | 0.196250 |
| 截至 2023 年末 | 0.225313 | 0.270000 | 0.270000 | 0.196250 |

八团队主分析的目标与参考都来自开发研究之外。9 篇文章和 1 个专利家族按共同作者或受让方合并，得到 23 个菜单、46 个不同产物、17 个带立体化学的骨架。每折按团队、分子和骨架隔离，折间复用参考。两种 D-opt 在七折选出相同顺序。精确优化前缀 log 行列式后平均损失为 0.10747。原方法在四队胜、三队负、一队平。若从评分中同时去掉收益最大的 Thorpe 和 Sherbrooke，两项比较都会反转。对每个团队在参考与目标两种角色中同步反射实测差值，256 种组合中有 113 种给出至少同样大的优势。详见[原始来源审查及比较](EXTERNAL_VALIDATION.md)。

按发表日回放只使用更早的参考和当时首次出现的目标结构。11 次文献事件中两次满足 8 个不同立体骨架的预算。在每次回放里，两种 D-opt 都选出了相同的顺序。Golosov 一组带来的收益超过了 Thorpe 的损失。若只按连接关系计数，Golosov 发表前仅有 7 个参考骨架。年度分析用同一批顺序服务所有晚于截止日的目标，后两年都只剩 Thorpe。按日期重新分析复用了已知测量。

[完整得分](results/frontier/transfer/estimates.csv) · [首次出现的资格和顺序](results/frontier/events) · [日期出处与分解](results/frontier/PUBLICATION_REPLAY.md) · [附表检索和排除记录](results/frontier/screen/README.md)

本轮另筛 15 篇文章的 18 份附表。6 份含 PAMPA 列，合计 170 行，按文件计有 89 个符合结构要求的分子。未找到同一母体、同一来源下可比较的两个合格产物。八团队的外部性来自作者分组和结构隔离。新回放和补筛均未增加外部团队。

## 方法学贡献

1. **已知参数范数上界。** 把可选行动向量按全支持基线中心化，记其张成空间为 A。对每个最远行动对应的最坏参数，求产生相同观测、且使全部行动打平的最小平方范数。归一到单位球后，所有这些值都大于 1，恰好等价于存在逐点不劣且能严格降低最坏期望损失的规则。二选一时等价于测量张成空间覆盖超过 50% 的对比平方长度。多选时覆盖不超过 50% 足以判定无法严格改善。[完整推导](results/frontier/UNIFORM_GEOMETRY.md)
2. **未知尺度。** 每个参数的损失除以其范数后，严格保护基线的最优最坏损失等于行动凸包到其与观测空间交集的有向 Hausdorff 距离。二选一确定性顺序、终点可随机时，无约束最优值为 d/(1+d)，其中 d 为最优可行面板的残余长度占比。[保护条件与特殊情形](results/frontier/RELATIVE.md)
3. **随机选一次参考。** 对线性无关的参考，利用对称性和对数尺度平均，把任意可测规则约化为带符号的权重，再求有限线性规划。按符号区域及活跃约束子集两种方法复算。10 个日历问题只对应 4 个不同菜单，覆盖 54,272 个符号区域。随机选择优于最佳固定单次测量，绝对改善在 0.00000352 至 0.000356 之间。这是归一化最坏风险，不能与上表的实测损失相减。[推导](results/frontier/SCALE_FREE.md) · [逐点约束](results/frontier/CAP.md) · [数值结果](results/frontier/cap)
4. **分段数可任意增加。** 构造 n 个正交参考与一个对称目标。即使只测一次，最优曲线也恰有 ⌈n/2⌉ 个严格下降的线性段，之后进入平台。48 组几何配置、480 次无对称约束的线性规划与解析解的最大差异为 2.78 × 10⁻¹⁵。[证明、闭式解及连续极限](results/frontier/ORTHOGONAL.md)

## 从失败中得到的可复用判据

在 Townsend 与 Kelly 间做了 440 次开发回放。先固定 5 种表示及选择准则，再计算新规则的外部损失。按两方向最差的相对损失选出的 NH 计数余弦在八团队得到 0.123059，落后同样规则的两种 D-opt（0.118872、0.118873）。Thorpe 三组计数均为 (0,1,0) 与 (0,2,0)，余弦归一化后重合。保留数值大小恢复了可分性，仍未获得正确的效应方向。[事先写定的分析规则](results/frontier/protocol.md) · [原始表示与两种修正](results/frontier/resolution) · [独立重算](results/frontier/verification.json)

再用开发数据学习何时相信指纹排序。若完整参考库最多保留对比能量 z，条件决策的最大偏向不超过 (1−√(1−z))/(1+√(1−z))。要超过开发集学得的偏向阈值 t，必须达到至少 4t/(1+t)² 的投影比例。这里 t = 0.000216659，需要 0.08663% 覆盖。Thorpe 在三个年份最多 0.03584%，9 个菜单与年份组合全部达不到。无论参考顺序和实际读数如何，这条规则都只能等概率选择。八团队的 19 个二选一菜单中也有 4 个达不到阈值。

若直接利用三个年份的实测答案调阈值，事后最优的最小改善是 0.016716。仅在开发集拟合后迁移，三个年份改善均为零。在这批数据中，事后最优值高估了开发集规则迁移后的收益。[事后上界与有理数验证](results/frontier/oracle/README.md) · [拟合与迁移结果](results/frontier/calibration) · [每组可达性](results/frontier/calibration/ceiling.csv)

## Reproduction

Use CPython 3.12 with the versions in [requirements-reference.txt](requirements-reference.txt). Run from B_PAMPA. The manifest checks all files in this extension except the manifest itself. For the numerical replay, first restore the six checksum-pinned historical inputs as described in [EXTERNAL_VALIDATION.md](EXTERNAL_VALIDATION.md). All tables referenced by later jobs remain fixed. The program reconstructs their values in a new directory and checks equality after text newline normalization.

~~~sh
python -m pip install -r requirements-reference.txt
python scripts/replay_frontier.py --verify
python scripts/test_decision_frontier.py
python scripts/replay_frontier.py --out runs/frontier_01 --workers 4
~~~

The first command below creates the figures. Compile the manuscript with pdfLaTeX and BibTeX.

~~~sh
python manuscript/draw_frontier.py
cd manuscript
pdflatex frontier.tex
bibtex frontier
pdflatex frontier.tex
pdflatex frontier.tex
~~~

The additional source screen has separate [retrieval and verification instructions](results/frontier/screen/README.md). It uses its own pinned CSVs. The numerical replay does not fetch external data. Platform-level differences in BLAS, LP solutions or serialization can affect byte comparison. The stored [verification report](results/frontier/FRONTIER_CHECK.md) describes the independent reconstruction.

### A two-dimensional example

The data-independent [diagnostic functions](scripts/decision_frontier.py) use only NumPy and SciPy. Start Python in B_PAMPA. Each row describes one option or one observation. Reference vectors need not be normalized. A known unit ball and an unknown scale lead to different answers even on the same input.

~~~python
from scripts.decision_frontier import diagnose, protected_choice
options = [[1, 0], [-1, 0]]
measurements = [[0.8, 0.6]]
result = diagnose(options, measurements)
print(result["maximum_visible_fraction"])  # 0.64
print(result["strict_improvement"])        # True on a known unit ball
print(result["protected_scale_risk"])      # 1.0 at unknown scale
print(protected_choice(options, measurements, [0.7]))  # [0.5 0.5]
~~~

A known-ball result of None marks the numerical boundary. The method returns infinity for an infeasible tie in the equality-constrained solve. For finite menus with a positive baseline, the unknown-scale routine checks the projection condition via a second linear program. Use [randomized_contrast.py](scripts/randomized_contrast.py) for a single randomized observation with a positive definite observation Gram and a unit target contrast. The code in [orthogonal_frontier.py](scripts/orthogonal_frontier.py) reproduces the synthetic theorem without any assay data.
