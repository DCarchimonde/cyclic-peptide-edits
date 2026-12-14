# PubChem、ChEMBL 37 与 Multi_DDPP 结构复核

2026-12-14 查得 2,156 项 ChEMBL 检测、8 项非 ChEMBL 的 PubChem 检测。相对 B58/B66 的三个检索词，扩展的 325 项 ChEMBL 检测未发现新的 PAMPA 位点组。分母包含细胞体系及关键词误命中。不同检索入口和历次审查存在交集，数量不能累加成独立来源数。

| 检索层 | 检测数 | 记录数 | 严格结构命中的检测数 | 位点组数 |
|---|---:|---:|---:|---:|
| B58/B66 原词，所有年份及已知文献 | 1,831 | 16,265 | 6 | 14 |
| PubChem 标题补充的 ChEMBL 检测 | 209 | 2,055 | 1 | 1 |
| ChEMBL 描述再补充 | 21 | 89 | 0 | 0 |
| PubChem 全字段关联及名称复筛 | 95 | 832 | 4 | 11 |
| PubChem 其他来源 | 8 | 3,545 | 0 | 0 |

记录按 ChEMBL activity 或 PubChem AID 内 CID 计数。5 个 ChEMBL 检测分别缺少 1 个 SMILES，已知记录中均没有符合大环条件的图，单独补齐缺失行仍凑不成两种产物。补充层的 5 项命中来自 1 项 RRCK 和 4 项 Caco-2，其中包括外排比。PubChem 其他来源即便合并全部 AID、取最大碎片并忽略立体化学，仍然找不到位点组。

## 文献核对

- 原词命中的 6 篇严格结构来源在去立体化学后均至少有一个骨架与旧档案重叠。Bockus 和 Golosov 两篇在保留立体信息时看似无交集，去掉立体信息后对应位点组的骨架均命中旧档案。Ly 的三个骨架全部命中 LiteFold 与 SWE。具体 DOI 和逐来源命中数见 `panel_sources.csv`。同文献内的不同测定和同骨架上的重复位点组不能直接视作独立样本。
- [Chatterjee 等，2007](https://doi.org/10.1021/jm701044r) 的 CHEMBL902035 在严格条件下无命中。仅放宽胍基末端 C=NH 双键的未指定立体信息后，出现 4 个含亲本的位点组，全部来自同一骨架。[补充资料](https://ndownloader.figshare.com/files/4670890) S5 表 1 的粗体标记可以独立还原原始编号组，亲本 1 对应 2、3、4，亲本 2 对应 5、6，亲本 3 对应 5、7，亲本 4 对应 6、7。S19 表 9 中 RGD1 至 RGD8 全部标为 ND（未检出），数值仅见于对照物。4 组均不能比较位点优劣。没有用零、检测限或相等名次替代 ND。补充资料 SHA-256 为 `000d347a2fc21a49d2ec28b3cc60633833b4b46bfcc8662915bf735fdb07aab4`。
- [Zhang 与 Pentikäinen](https://doi.org/10.1021/acs.jmedchem.5c02620) 的 [Multi_DDPP 数据](https://github.com/YUZhang-utu/Macro_permeability/tree/e3ed43c624b95924f6b49d791aabeebfd8d323fb/data) 中，主表 10,806 行归并成 10,523 个立体图。项目快照、LiteFold 和 SWE 并集覆盖其中 10,249 个。剩余 274 个图在严格或去立体条件下均无位点组。另附的外部表全部 40 行也没有位点组。

## 复算

用 `B_PAMPA/scripts` 下的脚本和项目已有环境运行。网络端点为 [ChEMBL](https://www.ebi.ac.uk/chembl/api/data/status.json)、[PubChem 目录](https://ftp.ncbi.nlm.nih.gov/pubchem/Bioassay/Extras/)、[ESearch](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pcassay&term=PAMPA&retmax=9999&retmode=json) 和 [PUG REST](https://pubchem.ncbi.nlm.nih.gov/rest/pug/)。从 B_PAMPA 目录执行以下命令。

```bash
python scripts/database_extension.py --cache cache/database_extension --out results/database_extension_recheck
```

PubChem 目录快照日期为 2026-12-09。标题检索命中 2,046 项，ESearch 全字段检索 PAMPA 命中 4,016 项，其中新增 2,262 项。全字段新增项只保留名称与通透性等词相关者，未穷尽其他命名。目录更新后，可在命令中添加 `--inventory results/database_extension/assay_inventory.csv` 按已发表选择重放并验证逐项投影的 SHA-256。ChEMBL 发布号、固定归档文件和项目参考快照必须匹配。输出目录与原始报告分开。

每个检测内部以原项目的可逆主链酰胺 N-甲基编辑规则核对已有产物，至少两种不同产物和不同位点才能构成一组。亲本可以仅由结构推断，`observed_parents` 另计实测库内有记录的亲本。严格模式保留连通性和全部已指定的立体信息，排除立体信息不全者。另两个模式用于发现可能漏检的结构。并集命中按去除相应甲基后的骨架计，未去重不同检测间的文献和骨架。数据库筛查只处理结构和元数据。另用 Poppler 执行 `python scripts/chatterjee_table9.py --out results/database_extension_recheck/chatterjee_table9.json`，单独核验上述原始表内的 ND 状态。未向主验证集加入样本。
