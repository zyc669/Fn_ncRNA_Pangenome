# Bakta 数据库下载期间，现在做什么

## 现在的目标

在 Bakta 数据库下载完成前，完成不依赖 Bakta 的准备工作。当前不开始正式的 CDS 内外候选分类。

## 当前进度

|任务|状态|说明|
|---|---|---|
|Rfam 15.1 扫描|已完成|653/653 个组装通过，原始命中 65,841 条|
|Rfam 原始结果记录|已完成|已写入总体分析计划|
|Rfam 命中去冗余|已完成|保留全部 `inc = !` 命中，按坐标重叠生成独立位点表，并单独保留截断状态|
|ANI/Mash 分层|待做|不依赖 Bakta，可现在开始|
|Bakta 数据库|下载中|数据库完成后先做小规模试跑|
|Bakta 统一注释|待做|需要固定版本和参数|
|候选 sRNA 构建|等待 Bakta|依赖统一 CDS 坐标|

## 现在按这个顺序做

### 任务一：整理 Rfam 命中并建立非冗余表

输入文件是 `results/rfam/cmscan/hits.tsv`。

扫描和原始结果统计已经完成。现在需要完成的是坐标级去冗余：

- 合并同一模型的重叠命中
- 标记多个模型命中同一位点
- 标记 5′、3′ 和双端截断
- 检查 accession、contig 和坐标
- 统计每个基因组的独立 RNA 位点

建议输出：

- `rfam_hits_nonredundant.tsv`
- `rfam_known_regions.bed`
- `rfam_family_presence_absence.tsv`
- `rfam_truncated_hits.tsv`

已完成的处理使用：

```text
python scripts/rfam/summary/build_nonredundant_hits.py
R --vanilla --slave -f scripts/rfam/summary/plot_rfam.R --args results/rfam/processed
python scripts/rfam/summary/make_rfam_preview.py
```

输出目录为 `results/rfam/processed/`。发现性统计保留全部通过 Rfam inclusion threshold 的命中。截断命中没有删除，`trunc` 状态在命中表、家族汇总和图中单独保留。坐标重叠仅用于生成独立基因组位点和 known-RNA mask，不改变家族存在矩阵中的命中记录。

`rfam_preview.html` 同时提供按 assembly accession 排列的 family × genome 矩阵，以及按当前 NCBI 名称临时分组的矩阵。当前名称只用于预览排序，待 Bakta 注释和 2026 分类完成后替换 genome metadata 即可重新生成。

### 任务二：做基因组分层

使用现有 FASTA：

1. Mash 或 sourmash 快速聚类
2. FastANI 确认主要近缘群体
3. 记录每个聚类中的 accession 和物种
4. 选择结构分析使用的代表基因组

输出 ANI 或距离矩阵、聚类结果、代表基因组清单和每个聚类的样本数量。

### 任务三：准备 Bakta 批处理清单

建立 `metadata/genome/bakta_manifest.tsv`，至少包含：

```text
accession
species
fasta_path
contig_count
genome_size
completeness
rfam_path
bakta_output_dir
bakta_version
bakta_database_version
status
```

### 任务四：准备 Bakta 试跑

数据库下载完成后，先选择 2–3 个样本：

- 一个 contig 较少的基因组
- 一个 contig 较多的基因组
- 一个不同物种或不同 ANI 分支的基因组

试跑必须检查：

- GFF3、GBFF、TSV 和 JSON 是否生成
- contig 名称是否保持不变
- GFF3 坐标是否落在 FASTA 范围内
- Rfam 命中是否能映射到 Bakta GFF3
- 单个样本耗时和内存

试跑通过后再提交 653 个基因组的批量任务。

### 任务五：检查软件环境

记录以下软件的路径和版本：

- Bakta
- MAFFT
- ViennaRNA
- LocARNA
- RNAz
- CMfinder
- R-scape
- Infernal
- Prodigal
- RNAcode
- FastANI 或 Mash
- TransTermHP 或 ARNold
- IPknot

### 任务六：整理转录组样本

建立 RNA-seq 样本表，记录样本 ID、对应 accession、测序类型、是否有 dRNA-seq、是否有 Term-seq、测序深度、原始数据路径和质量控制状态。

## 现在不要做什么

在 Bakta 注释完成前，先不要定稿：

- CDS 内外候选分类
- UTR 判断
- 反义 CDS 判断
- CDS 重叠候选编码潜能
- 新 sRNA seed
- 结构候选最终评分

这些内容都依赖统一的 CDS 坐标。

## Bakta 下载完成后的直接步骤

```text
数据库检查
    ↓
2–3 个基因组试跑
    ↓
检查 GFF3 与 FASTA 一致性
    ↓
批量注释 653 个基因组
    ↓
提取 CDS 和 feature
    ↓
开始候选 RNA 构建
```

## 当前阶段完成标准

完成以下六项后，可以进入候选构建：

- Rfam 非冗余表已生成
- Rfam 坐标已通过 FASTA 核对
- ANI 或其他分层依据已确定
- Bakta manifest 已完成
- Bakta 小规模试跑已通过
- Bakta GFF3 与 FASTA 的 contig ID 和长度一致
