#!/usr/bin/env bash
#SBATCH --job-name=Fn_report
#SBATCH --partition=cu
#SBATCH --nodelist=cu01
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=02:00:00
#SBATCH --output=logs/report_%j.log
set -eu
[[ -n "${SLURM_JOB_ID:-}" && "$(hostname -s)" == cu01 ]] || exit 1
/home/xuhuan/miniconda3/envs/sRNA_analysis/bin/python ../../scripts/rfam/summary/rfam_summary.py "$@"
