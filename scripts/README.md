# 分析脚本

脚本按分析模块组织。当前的 [rfam/](rfam/) 模块负责已知 RNA 家族注释。查看本批次作业号、输出路径及字段含义，请参阅[项目结果说明](../README.md)。

## Rfam 脚本分工

| 阶段 | 脚本 | 职责 |
|---|---|---|
| 配置 | [database_paths.sh](rfam/config/database_paths.sh) | 指定 Rfam 15.1 模型和 Clan 文件，检查文件与四个索引是否可读且非空 |
| 准备 | [prepare_rfam.py](rfam/submit/prepare_rfam.py) | 检查 653 条输入记录、编号唯一性和 FASTA 路径，将两个试跑样本排在任务清单最前面 |
| 提交 | [submit_rfam.sh](rfam/submit/submit_rfam.sh) | 创建工作目录、记录作业号、防止重复提交，并设置 Slurm 依赖 |
| 计算 | [rfam.sbatch](rfam/analysis/rfam.sbatch) | 每项处理一个组装，核对 SHA256，执行 cmscan，检查 contig 数、命中坐标和输出完整性 |
| 汇总调度 | [rfam_summary.sbatch](rfam/summary/rfam_summary.sbatch) | 在批量结束后通过 Slurm 调用最终汇总 |
| 结果整理 | [rfam_summary.py](rfam/summary/rfam_summary.py) | 校验输出和命中数，解析格式 2，合并原始命中并生成逐样本状态和物种汇总 |
| 逐 GCF 统计 | [summarize_hits_by_assembly.py](rfam/summary/summarize_hits_by_assembly.py) | 为每个 GCF 列出 family、命中数、Clan 和截断统计 |

## 提交方式

**当前批次已经提交，无需重复执行。** 下列命令供后续新批次参考，均从仓库根目录发起。每次测试提交前须先取得用户确认。测试、计算和汇总均通过 Slurm 在 `cu01` 执行，禁止在 `mu01` 直接运行测试或分析。

1. 获得确认后，使用 `bash scripts/rfam/submit/submit_rfam.sh --pilot-only` 提交两个试跑。脚本还会提示输入 `YES`。
2. 使用 `bash scripts/rfam/submit/submit_rfam.sh --continue` 复用已有试跑作业号，安排批量和汇总。批量依赖试跑全部成功（`afterok`），汇总等待批量结束（`afterany`）。
3. 在 `results/rfam/qc/` 查看 `rfam_pilot.id`、`rfam_batch.id` 和 `rfam_report.id`。若已存在作业号，先核对队列，保留原有任务清单的行序。

## 运行环境与参数

提交入口使用服务器上的 `sRNA_analysis` 环境。输入来自 [rfam_inputs.tsv](../metadata/genome/rfam_inputs.tsv) 和 [rawdata/genome/](../rawdata/genome/)。计算和汇总脚本依赖提交入口设置的工作目录 `results/rfam/`。

每个组装使用两个搜索线程，按全部 contig 的总碱基数计算 `-Z = 2 × bp / 1,000,000`。搜索使用 `--cut_ga --rfam --nohmmonly`，通过 `--fmt 2 --clanin` 记录重叠情况，使用 `--noali` 省略详细比对。当前脚本每个计算任务申请 24 GiB，已启动的首批试跑沿用提交时的 8 GiB。

[模块运行说明](rfam/README.md) · [Rfam 官方注释教程](https://docs.rfam.org/en/latest/genome-annotation.html)
