# Rzepiela 2022 公开来源核验

核验范围限于论文方法、书目信息、补充说明及作者名单。未打开待评 CSV，未读取候选物的渗透性数值，未做评分。重复结构的数量来自任务说明。

**重复记录的独立性无法核实。** [ACS 论文与附件说明](https://doi.org/10.1021/acs.jmedchem.1c02090)将数据描述为结构字符串与 PAMPA 有效渗透系数的对数，渗透系数采用 cm/s。公开说明没有将相同 SMILES 的记录对应到独立样品、批次、板孔或实验日期。重复录入、同一化合物多次测量、不同批次和结构表达未区分的样品都能造成相同的结构字符串。现有证据不足以在这些解释间作出选择，也不足以从重复行确定仪器误差或独立复现次数。

**精度与检测限未得到原始方法支持。** [补充 PDF](https://doi.org/10.1021/acs.jmedchem.1c02090.s002) 的图 S3（S4 页）描述溶解度筛分和分组，不能据此确定 PAMPA 定量下限。S28–S30 讨论建模误差，S31–S40 是代表性 HPLC 色谱图。可查材料未说明重复行含义、PAMPA 检测限、低于阈值的编码、取整规则或逐记录误差。正文方法部分受订阅限制。这些事项保持未知。后续 [Scientific Data 数据库论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11698989/) 在 Data Records 中将该文献列为参考文献 29，称该组数据测量条件一致。该文属于二次整理，未提供重复记录的独立性证据。

**更正与版本。** 截至本次核验，[PubMed](https://pubmed.ncbi.nlm.nih.gov/35861996/) 和 [Crossref 元数据](https://api.crossref.org/works/10.1021/acs.jmedchem.1c02090) 未显示关联更正，[OpenAlex](https://openalex.org/W4286491297) 未标为撤稿。本轮核对的 ACS Figshare 书目快照 [20349235](https://doi.org/10.1021/acs.jmedchem.1c02090.s001) 与 [20349238](https://doi.org/10.1021/acs.jmedchem.1c02090.s002) 均标注 v1。附件目录对原始集合规模的文字有出入，无法据此说明结构重复的来源。

**作者独立性。** Rzepiela、Viarengo-Baker、Tatarskii、Kombarov 与 Whitty 五位作者的规范化姓氏加名字首字母，与先前 18 个来源和 6 个同分子式来源的名单无交集。Hosono 预印本和正式论文分开核对，因此有 25 份名单。另查 Viarengo、Baker、Tatarsky、Tatarski 和 Tatarskiy 等变体也无命中。署名单位为 Pyxis Discovery、Boston University 和 Asinex。这一比对支持发表团队分离，无法据此核实测量场地、仪器或实验人员的独立性。

离线核对脚本只读取项目内原有的作者哈希清单，输出与 author_check.json 对照。它不需要待评数据文件。

~~~sh
python scripts/check_rzepiela_authors.py --roster results/value/formula/formula_authors.csv
~~~
