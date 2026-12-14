# 专利与非英文资料的外部验证筛查

2026-12-14。核查 16 份专利公开或授权文本，以及 7 份学位、研究报告或论文 PDF，共 3332 页。另核查 1 份论文补充材料 DOCX。文件数包含同族及旧来源。筛查没有新增可用于 B 线的独立菜单。现有资料中没有一份因下载失败而等待用户代取。

## 两项可复算的判定

1. [US11001609B2 表 3](https://patents.google.com/patent/US11001609B2/en) 复测的 12 条序列全部命中 6941 条参考表的 2020_Townsend 来源。逐一保留残基构型，表中小写 l 在网页转录为数字 1。核查按原文顺序列出唯一匹配的 record_id。判定限于这 12 条序列，同团队的表 2 混合库尚未逐行做化学图比较。
2. [Salveson 等的论文](https://doi.org/10.1126/science.adk1687) 与 JP2025503658A、US20250111889A1 有关联。对论文[补充材料](https://pmc-oa-opendata.s3.amazonaws.com/PMC13763402.1/NIHMS2211220-supplement-Supplementary_Material.docx)核查了分析谱附录的 76 个编号。这里的 76 是结构筛查范围，包含直链对照，不代表 76 个可用 PAMPA 数值。

同母体仅改变酰胺 NMe 位置的两个成员应保留主链原子类型和分子式。依据作者的 Chemotype and sequence alphabetization 小节，先匹配样本名前缀中的标准化主链编码，去掉名称带 linear 的对照，得到 247 对。再比对谱图标明的 calculated mass，允许 0.01 Da 的末位差。剩余两对按原始结构图复核如下。

|编号|DOCX 内结构图|判断|
|---|---|---|
|aabi-MPRO-1k、aabi-MPRO-1jd|word/media/image109.png、image141.png|均无主链 NMe，芳香侧链取代不同|
|aabi-MPRO-1ga、aabi-MPRO-1gd|word/media/image119.png、image135.png|均无主链 NMe，氯取代位置不同|

该筛查依赖作者的命名与质量标注以及 OCR 的准确度。脚本复现两个必要条件，最终结构判读由人工对照。没有解析 PAMPA 图 S12 的数值、排名或误差。专利的整本 PDF 已按哈希固定，扫描版及图像表格另按来源索引中的位置核对，全文检索为零不代表无实验。

## 复算

下列命令在本目录执行。标准库可核查已存的结构筛查表和项目参考序列。第二条中的路径应指向 B_PAMPA/data/processed/pampa.csv。完整下载与核查另需 PyMuPDF 1.26.6、Tesseract 5.5.0 和英语 OCR 数据。

```bash
python verify.py
python verify.py --reference /path/to/B_PAMPA/data/processed/pampa.csv
python verify.py --check-files --ocr --reference /path/to/B_PAMPA/data/processed/pampa.csv
```

- `sources.tsv` 逐项列出原文定位、判定与同族线索。页码从 PDF 第一页起算。
- `manifest.json` 保存 24 个下载地址与 SHA-256，PDF 另列可抽取文字的页数及 PAMPA 关键词页。US11939403、US20250111889A1、WO2013030208A1 为扫描版。
- `salveson_lcms.tsv` 只保留测量对象编号、主链编码、标注质量和附图路径。脚本按 DOCX 的分析谱标题和图像关系定位 LCMS 面板。
- `verified.json` 记录结构筛查和原参考表的匹配结果。完整核查已用本地的 24 个原始文件复算通过。首次运行会下载原件并校验，离线复算可用 `--cache` 指向同名文件目录。只保留索引，不向代码仓库分发原始资料。
