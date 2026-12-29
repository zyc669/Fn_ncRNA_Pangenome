#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../../.."
mkdir -p results/rfam/{logs,qc,cmscan}
cd results/rfam
exec 8>logs/submit_rfam.lock
flock -n 8
case "${1:-}" in
    --continue)
        pilot=$(cat qc/rfam_pilot.id)
        [[ "$pilot" =~ ^[0-9]+$ ]] || exit 1
        ;;
    --pilot-only)
        test ! -e qc/rfam_pilot.id || { echo "Existing pilot"; exit 1; }
        read -r -p "Submit two cmscan tests on cu01? Type YES: " answer
        [[ "$answer" == YES ]] || exit 1
        ;;
    *) echo "Usage: $0 --pilot-only | --continue" >&2; exit 2 ;;
esac
for stage in batch report; do
    test ! -e "qc/rfam_$stage.id" || { echo "Existing job: $stage"; exit 1; }
done
export PATH=/home/xuhuan/miniconda3/envs/sRNA_analysis/bin:$PATH
source ../../scripts/rfam/config/database_paths.sh
command -v cmscan >/dev/null
python ../../scripts/rfam/submit/prepare_rfam.py
submit() {
    local stage=$1 id
    shift
    id=$(sbatch --parsable --chdir="$PWD" "$@")
    id=${id%%;*}
    echo "$id" > "qc/rfam_$stage.id"
    echo "$stage $id"
}
if [[ "$1" == --pilot-only ]]; then
    submit pilot --array=1-2 ../../scripts/rfam/analysis/rfam.sbatch
    exit 0
fi
submit batch --dependency=afterok:"$pilot" --array=3-653%9 ../../scripts/rfam/analysis/rfam.sbatch
submit report --dependency=afterany:$(cat qc/rfam_batch.id) ../../scripts/rfam/summary/rfam_summary.sbatch --final
