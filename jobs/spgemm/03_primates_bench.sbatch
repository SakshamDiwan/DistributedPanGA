#!/bin/bash
#SBATCH --account=m4341
#SBATCH --constraint=cpu
#SBATCH --qos=regular
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=16
#SBATCH --cpus-per-task=16
#SBATCH --exclusive
#SBATCH --time=01:00:00
#SBATCH --job-name=pga-primates
#SBATCH --output=%x.%j.log
set -eo pipefail
source "$HOME/pga-jobs/spgemm/bench.sh"
set -u
case "${PGA_PRIMATES:-4}" in
    4) dataset=primates4 ;;
    14) dataset=primates14 ;;
    *) echo "Expected PGA_PRIMATES=4 or 14" >&2; exit 2 ;;
esac
benchmark "$dataset" "$fixture/$dataset-chr6/${dataset}_chr6" 10 "$SLURM_NTASKS" "$fixture/$dataset-chr6/gold.fixed.sorted.paf"
