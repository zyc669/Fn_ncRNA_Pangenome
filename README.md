# Fn ncRNA Pangenome

本项目使用 Infernal 1.1.5 的 `cmscan` 和 Rfam 15.1，注释 653 个 *Fusobacterium* 基因组中的已知 RNA 家族。后续比较家族分布和拷贝数时，以带版本号的 RefSeq 组装编号关联样本和命中记录。

[样本工作簿](metadata/Fn_Metadata_clean_single.xlsx) · [分析输入清单](metadata/genome/rfam_inputs.tsv) · [基因组 FASTA](rawdata/genome/) · [脚本导航](scripts/README.md)

## 当前批次

截至 2026-12-27 06:09（UTC+8），Rfam 15.1 的 `cmscan` 批次已完成。两个试跑、651 个批量任务和汇总任务均成功，653/653 个组装通过验收。原始命中表共包含 65,841 条命中，仍保留重叠命中，不能直接当作独立 RNA 拷贝数。

| 作业号 | 范围 | 启动条件 | 每任务申请 |
|---|---|---|---|
| 3650561 | 试跑，任务 1–2 | 已完成 | 3 核，8 GiB |
| 3650563 | 批量，任务 3–653，最多并发 9 | 已完成 | 3 核，24 GiB |
| 3650564 | 汇总与校验 | 已完成 | 1 核，2 GiB |

在仓库根目录查看队列和作业历史。

```bash
squeue -j 3650561,3650563,3650564
sacct -j 3650561,3650563,3650564 --format=JobID,State,ExitCode,Elapsed,MaxRSS
```

## 如何查看结果

所有路径均相对于 [results/rfam/](results/rfam/)。本批次汇总显示全部 653 个组装通过，没有失败或缺失输入。使用合并表前仍应结合重叠标记进行去冗余处理。

| 文件 | 生成时机 | 内容 |
|---|---|---|
| [qc/rfam_jobs.tsv](results/rfam/qc/rfam_jobs.tsv) | 提交前 | 无表头，行号对应数组任务号，两列为组装编号和 FASTA 的 SHA256 |
| [logs/](results/rfam/logs/) | 作业运行时 | 每项计算的标准输出、错误日志及汇总日志 |
| `cmscan/<ID>/<ID>.tblout` | 单样本检查通过后 | 含 Clan 和重叠标记的原始命中表 |
| `cmscan/<ID>/<ID>.report` | 单样本检查通过后 | 搜索参数与各 contig 的扫描报告 |
| `cmscan/<ID>/resources.txt` | 单样本检查通过后 | 耗时（秒）、峰值内存（KiB）、退出码 |
| `RFAM_SUMMARY.md` | 汇总时 | 按 NCBI 物种分组的完成情况和失败编号 |
| `qc/rfam_status.tsv` | 汇总时 | 逐组装状态、命中数、日志位置和失败原因 |
| `cmscan/hits.tsv` | 最终汇总时 | 通过校验的组装中所有原始命中，每行一条 |

例如，试跑任务 1 对应 `GCF_000007325.1`。可查看 [运行日志](results/rfam/logs/rfam_3650561_1.out) 和 [错误日志](results/rfam/logs/rfam_3650561_1.err)。以点开头的临时目录可能只含部分输出，不纳入汇总。

## 如何解读 hits.tsv

- **定位**。用 `assembly` 和 `contig` 确定序列。`seq_from` 和 `seq_to` 保留原始方向，`start` 和 `end` 从小到大排列，坐标从 1 开始且包含两端。链方向见 `strand`。
- **识别家族**。`accession` 是 Rfam 家族编号，`family` 是家族名称，`clan` 表示所属家族簇。搜索使用家族特异的 GA 阈值。
- **评估重复与截断**。汇总保留重叠命中。结合 `olp`、`score`、`E-value` 和 `trunc` 检查候选位点。同一位点可能匹配多个模型，原始行数不能直接当作独立 RNA 拷贝数。
- **解释零命中**。先确认样本在状态表中为 `complete`。失败或缺失的组装应视为数据缺失。零命中仅表示本次搜索未检出达到阈值的匹配。
