#!/bin/bash
#SBATCH --account=m4341
#SBATCH --constraint=cpu
#SBATCH --qos=debug
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=8
#SBATCH --cpus-per-task=32
#SBATCH --exclusive
#SBATCH --time=00:30:00
#SBATCH --job-name=pga-small
#SBATCH --output=%x.%j.log
set -eo pipefail
source "$HOME/pga-jobs/spgemm/bench.sh"
set -u
# A single case fits a debug retry when a full sweep exceeds the walltime.
case ${PGA_CASE:-all} in
    all) cases=(yeast10 scer10 yeast50 yeast100) ;;
    yeast10|scer10|yeast50|yeast100) cases=("$PGA_CASE") ;;
    *) echo "Unknown PGA_CASE: $PGA_CASE" >&2; exit 2 ;;
esac
for trial in "${cases[@]}"; do
    case "$trial" in
        yeast10) benchmark yeast7 "$fixture/yeast/yeast7" 10 8 "$SCRATCH/pga-human/yeast7-fgafix-login/fixed.sorted.paf" ;;
        scer10) benchmark scerevisiae8 "$fixture/scerevisiae8/scerevisiae8" 10 8 ;;
        *) benchmark yeast7 "$fixture/yeast/yeast7" "${trial#yeast}" 8 ;;
    esac
done
