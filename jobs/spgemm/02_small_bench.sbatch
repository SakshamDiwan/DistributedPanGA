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
benchmark yeast7 "$fixture/yeast/yeast7" 10 8 "$SCRATCH/pga-human/yeast7-fgafix-login/fixed.sorted.paf"
benchmark scerevisiae8 "$fixture/scerevisiae8/scerevisiae8" 10 8
for f in 50 100; do benchmark yeast7 "$fixture/yeast/yeast7" "$f" 8; done
