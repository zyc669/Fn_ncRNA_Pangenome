# Rfam 15.1 · cmscan

在仓库根目录运行 `python scripts/rfam/submit/prepare_rfam.py` 可单独检查 653 个输入并生成任务清单，不会提交作业。输入来自 `metadata/genome/rfam_inputs.tsv` 和 `rawdata/genome/*.fna`。每个任务启动时核对 FASTA 的 SHA256。

每次提交测试前须先征得用户确认。仅提交两项试跑使用 `bash scripts/rfam/submit/submit_rfam.sh --pilot-only`，执行时需输入 YES 确认。已有作业号时默认禁止重复提交。

确认需要提交后，在仓库根目录运行 `bash scripts/rfam/submit/submit_rfam.sh --continue`。入口会设置工作目录、检查 config/database_paths.sh 中的数据库与索引，并复用 qc/rfam_pilot.id 记录的现有试跑，向 cu01 提交依赖试跑成功的批量数组（最多同时运行 9 个，合计申请 27 核和 216 GiB）和最终汇总。每个样本申请 3 个 CPU 和 24 GiB，使用 2 个计算线程。试跑峰值内存超过 12 GiB 时暂停后续批次。不要直接提交单独的 sbatch 文件。

分析脚本 analysis/rfam.sbatch 使用组装总长度的两倍（Mb）作为 -Z。按 Rfam GA 阈值报告命中，使用 --fmt 2 和 --clanin 标记重叠。保留所有重叠命中。原始表中 idx 需结合组装和 contig 解读。

输出位于 results/rfam/。logs/ 保存日志，qc/ 保存任务映射、作业号和状态，cmscan/ 保存单样本输出及最终 hits.tsv。汇总任务会更新 RFAM_SUMMARY.md。最终汇总由 Slurm 调用 summary/rfam_summary.sbatch。
