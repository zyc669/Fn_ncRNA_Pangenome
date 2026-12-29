# 现阶段文献阅读计划

## 阅读原则

每篇文献只回答一个和当前项目有关的问题。阅读时重点记录研究对象、候选 RNA 定义、证据类型、模型阈值、CDS 重叠处理方式、截断处理方式和验证方法。

## 第一组：泛基因组基础

|文献|阅读重点|对本项目的用途|
|---|---|---|
|Tettelin et al., 2005, PNAS|pan-genome、core genome、dispensable genome 的定义|确定新 sRNA 家族如何分类|
|Vernikos et al., 2015, Nature Reviews Genetics|开放型和封闭型泛基因组|解释 653 个基因组中的家族数量|
|Tonkin-Hill et al., 2020, Genome Biology, Panaroo|注释错误和碎片化的影响|理解统一 Bakta 注释的必要性|
|Page et al., 2015, Bioinformatics, Roary|蛋白编码基因聚类和矩阵|参考 presence/absence 矩阵方法|

### 读完需要回答

1. 物种内部样本数差异会不会影响 sRNA 家族频率？
2. 单个基因组特异候选如何排除装配或注释错误？
3. 什么时候把一个家族称为 core、accessory 或 lineage-specific？

## 第二组：细菌 sRNA 生物学（已完成基础阅读）

|文献|阅读重点|对本项目的用途|
|---|---|---|
|Gottesman, 2005, Trends in Genetics|细菌 sRNA 调控的基本分类|建立 sRNA 类型框架|
|Storz, Vogel and Wassarman, 2011, Cold Spring Harbor Perspectives in Biology|Hfq 依赖和非 Hfq 依赖 sRNA|理解候选的可能功能类型|
|Georg and Hess, 2011, MMBR|cis-antisense RNA|解释反义 CDS 重叠候选|
|Wagner and Romby, 2015, Advances in Genetics|细菌和古菌 small RNA|补充 sRNA 分类和功能背景|

### 读完需要回答

- 反义 CDS 候选是否需要单独建立家族？
- 同一条链 CDS 内部候选是否可能是 leader RNA、riboswitch 或小肽编码区？
- 基因组位置是否支持 cis-regulatory RNA 的解释？

### 当前状态

这一组的基础概念已经完成。后续不再重复阅读综述，转向 CDS 重叠候选、反义 RNA、leader RNA、riboswitch 和小 ORF 误判的具体研究。

## 第三组：Rfam、CMfinder 和 Infernal（已完成基础阅读）

|资料|需要理解的内容|对本项目的用途|
|---|---|---|
|Rfam 数据库系列论文|seed、full alignment 和 RNA family 的定义|理解已知家族和新家族边界|
|Nawrocki and Eddy 的 Infernal 方法论文|covariance model 原理|建立新 sRNA 家族模型|
|Infernal 1.1 论文|`cmbuild`、`cmcalibrate`、`cmsearch`|设计全基因组回搜|
|Yao et al. 的 CMfinder 方法论文|保守 RNA 结构 motif 发现|从候选组中发现结构模式|

### 读完需要回答

- seed 中需要多少条序列才适合建模？
- 家族边界如何确定？
- 弱命中、截断命中和远缘同源如何分级？
- 如何证明新家族不是 Rfam 已知家族的重复？

### 当前状态

这一组的方法基础已经完成。后续重点转向 seed alignment 质量控制、家族边界、模型阈值校准、弱命中和远缘同源的判定。

## 第四组：结构保守性和协变

|工具或方法|需要理解的问题|
|---|---|
|RNAfold|单条序列的结构稳定性如何解释|
|RNAalifold|多序列共识结构如何形成|
|RNAz|序列保守和结构稳定如何联合评估|
|LocARNA|低序列相似性时如何进行结构感知比对|
|CMfinder|如何发现保守结构 motif|
|R-scape|补偿性突变是否具有统计显著性|

### 读完需要回答

- 低 MFE 是否只是 GC 含量造成？
- RNAz 阳性是否需要多个近缘序列支持？
- R-scape 没有显著协变时，候选能否保留为低等级候选？
- CDS 内部的结构信号是否可能来自密码子约束？

## 第五组：sRNA 发现和转录组

建议阅读 ANNOgesic、sRNAfinder、sRNAPipe、dRNA-seq 和 Term-seq 相关论文，以及使用 RNA-seq 识别 antisense RNA 和新 ncRNA 的研究。

### 重点问题

1. 少量 RNA-seq 数据适合做候选发现，还是适合做候选验证？
2. 未检测到表达能否说明基因组中不存在该 sRNA？
3. RNA-seq 覆盖边界与基因组候选边界是否一致？
4. 转录证据如何加入候选评分，而不是成为唯一硬条件？

## 第六组：ncRNA 比较基因组学

检索关键词：

- `bacterial non-coding RNA pangenome`
- `sRNA comparative genomics`
- `lineage-specific bacterial sRNA`
- `antisense RNA pangenome`
- `ncRNA presence absence bacteria`
- `covariance model bacterial sRNA discovery`
- `Fusobacterium small RNA`
- `Fusobacterium non-coding RNA`

优先寻找以下文章：

- 多菌株或多物种 sRNA 家族研究
- 结合共线性和结构保守性发现新 sRNA 的研究
- 把 ncRNA 家族分布映射到系统发育树的研究
- 对谱系特异 sRNA 进行实验验证的研究
- 讨论模型阈值和家族边界的研究

## 后续阅读顺序

### 第一优先级：候选发现方法

1. 细菌 sRNA comparative genomics
2. ANNOgesic、sRNAfinder 和 sRNAPipe 方法论文
3. 结合共线性和保守结构发现新 sRNA 的研究

### 第二优先级：结构统计和模型阈值

1. RNAz 的背景模型和随机化方法
2. R-scape 的协变显著性和系统发育校正
3. covariance model 的 seed 质量和阈值校准
4. 远缘 RNA 同源搜索和家族边界判定

### 第三优先级：CDS 重叠和转录边界

1. antisense RNA 的比较基因组研究
2. leader RNA、riboswitch 和小 ORF 误判研究
3. dRNA-seq 识别 TSS 的研究
4. Term-seq 识别转录终止边界的研究

### 第四优先级：贴近当前物种

1. *Fusobacterium* 转录组研究
2. *Fusobacterium* ncRNA 或 sRNA 研究
3. *Fusobacterium* 物种间比较基因组研究
4. 近缘属的细菌 ncRNA 家族研究

## 文献笔记模板

```text
Citation:
研究问题:
数据类型:
候选定义:
使用的软件:
核心证据:
阈值:
如何处理 CDS 重叠:
如何处理截断或弱命中:
如何验证:
对当前项目的直接启发:
局限性:
```

## 当前最重要的三个问题

1. 如何区分真实谱系特异 sRNA 和装配或注释造成的假阳性。
2. 如何证明候选具有 RNA 结构保守性，而不是单纯的 GC 含量或蛋白编码约束效应。
3. 如何把不同物种中的候选合并成同一 RNA 家族，同时避免错误合并非同源序列。
