#!/usr/bin/env bash
#SBATCH --job-name=Fn_Rfam
#SBATCH --partition=cu
#SBATCH --nodelist=cu01
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=3
#SBATCH --mem=24G
#SBATCH --time=24:00:00
#SBATCH --output=logs/rfam_%A_%a.out
#SBATCH --error=logs/rfam_%A_%a.err
set -euo pipefail
[[ -n "${SLURM_JOB_ID:-}" && "$(hostname -s)" == cu01 ]] || { echo "Requires Slurm on cu01" >&2; exit 1; }
export LC_ALL=C OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export PATH=/home/xuhuan/miniconda3/envs/sRNA_analysis/bin:$PATH
source ../../scripts/rfam/config/database_paths.sh
read -r id hash < <(sed -n "${SLURM_ARRAY_TASK_ID}p" qc/rfam_jobs.tsv)
[[ "$id" =~ ^GCF_[0-9]{9}\.[0-9]+$ ]]
echo "$id $(hostname) $(date -Is)"
trap 'rc=$?; echo "exit=$rc elapsed=$SECONDS"; exit "$rc"' EXIT
fa=../../rawdata/genome/$id.fna
echo "$hash  $fa" | sha256sum -c -
exec 9>"logs/$id.lock"
flock -n 9
if [[ -d cmscan/$id ]]; then
    cd cmscan/"$id"
    sha256sum -c checked.sha256
    grep -Fxq "$hash" input.sha256
    exit 0
fi
work=$(mktemp -d "cmscan/.$id.XXXXXX")
echo "$work"
echo "$hash" > "$work/input.sha256"
read -r bp contigs < <(awk '/^>/{c++;next} {gsub(/[[:space:]]/,"");n+=length} END{print n,c}' "$fa")
(( bp > 0 && contigs > 0 ))
Z=$(awk -v bp="$bp" 'BEGIN {printf "%.6f", 2*bp/1000000}')
echo "bp=$bp contigs=$contigs Z=$Z"
/usr/bin/time -f '%e %M %x' -o "$work/resources.txt" \
    cmscan --cpu "$((SLURM_CPUS_PER_TASK - 1))" -Z "$Z" \
    --cut_ga --rfam --nohmmonly --fmt 2 --clanin "$RFAM_CLAN" --noali \
    --tblout "$work/$id.tblout" -o "$work/$id.report" "$RFAM_CM" "$fa"
grep -Eq '^# *\[ok\]' "$work/$id.tblout"
test "$(grep -c '^Query:' "$work/$id.report")" -eq "$contigs"
awk '
    FNR==NR {
        if (/^>/) {c=substr($1,2); n[c]=0; next}
        gsub(/[[:space:]]/,""); n[c]+=length; next
    }
    /^#/ || !NF {next}
    NF<26 || !($4 in n) || $10<1 || $11<1 || $10>n[$4] || $11>n[$4] {exit 1}
    {h++}
    END {print h+0}
' "$fa" "$work/$id.tblout" > "$work/count"
cat "$work/resources.txt"
du -sk "$work"
(cd "$work"; sha256sum "$id.report" "$id.tblout" resources.txt input.sha256 count > checked.sha256)
mv -T "$work" "cmscan/$id"
if (( SLURM_ARRAY_TASK_ID <= 2 )); then
    awk '$1>43200 || $2>12582912 || $3!=0 {exit 1}' "cmscan/$id/resources.txt"
    test "$(du -sk "cmscan/$id"|cut -f1)" -lt 524288
fi
