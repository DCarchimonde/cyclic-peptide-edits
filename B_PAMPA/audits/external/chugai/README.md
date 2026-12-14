# Chugai 的 DP-701 与 DP-702 复核

**两条编号、立体结构、通透性方向和数量级均吻合。** DP-701 的 Pe 是 DP-702 的 1.24 倍。两条均已存在于参考集，不能按独立外验计数。

|专利编号|CycPeptMPDB ID|按序列正向计的 NMe 位点|专利中 MePhe 列号|原表 iPAMPA Pe|原值取 log₁₀|库内 log₁₀ Pe|
|---|---:|---|---:|---:|---:|---:|
|DP-701|666|4、6、7|2|3.1 × 10⁻⁵|−4.508638|−4.51|
|DP-702|667|4、5、6|4|2.5 × 10⁻⁵|−4.602060|−4.60|

以 D-Val 为序列第 1 位，原专利表 11-1 该段的列号依次为 8 至 1，末端为 H-1。两条均含第 4 和第 6 位的 NMe，差别是另一个 NMe 在第 7 或第 5 位。两条的 HELM 都记为 1:R1–8:R3。原图与库内结构均显示第 8 位 Asp 通过侧链闭环，另一羰基连接哌啶。两者均为 25 元大环，8 个 α 碳的 CIP 构型依序为 R、S、S、S、S、S、S、S，Thr 的 β 碳为 R。平均分子量均为 1016.3。

表 11-5 的原表头为 iPAMPA Pe，未在表头印出单位。项目按 [CycPeptMPDB 的单位约定](https://doi.org/10.1021/acs.jcim.2c01573)使用 cm/s 取十进对数。按原表数值计算，差为 0.09342 个对数单位，两条分别四舍五入后相差 0.09。表中没有提供这对测值的重复误差，无法据此判断差异是否超出实验波动。

## 证据与复算

- [US9409952B2](https://patents.google.com/patent/US9409952B2/en) 表 11-1 和 11-5 提供原序列和实测值。脚本读取[美国授权文本的表格](https://patents.justia.com/patent/9409952)。
- [同族 EP3974563A1 PDF](https://patentimages.storage.googleapis.com/56/91/10/6bd88e89d6acb8/EP3974563A1.pdf) 第 580 页上、下两幅结构图与第 771 页第一栏两条测值已人工核对。脚本校验原文件哈希，并按图中记录的立体构型、环连接、侧链和 NMe 位点检查库内分子图。该分案与美国授权本为同源证据。
- `check_dp.py` 读取 B_PAMPA 下的 `data/raw/litefold_pampa.jsonl` 和 `data/processed/pampa.csv`，对照母库镜像和项目表，输出 `dp_pair.json` 所列结果。复算使用 RDKit 2026.09.3。本地未保存原始资料时脚本可按其中固定的 URL 与 SHA-256 读取专利和镜像。

```bash
python check_dp.py /path/to/B_PAMPA --us /path/to/US9409952B2.html --ep /path/to/EP3974563A1.pdf
```
