#!/bin/bash
#SBATCH -A m4341
#SBATCH -C cpu
#SBATCH -q debug
#SBATCH -N1
#SBATCH -n1
#SBATCH -c8
#SBATCH -t 00:12:00
#SBATCH -J pga-final-collect
#SBATCH -o %x.%j.log
set -eo pipefail
module load python
set -u
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1
root=$SCRATCH/pga-eval-$SLURM_JOB_ID
mkdir "$root"
archive=${PGA_EVAL:?immutable evaluation archive}
candidate=$SCRATCH/pga-eval-62739306
f50_reference=$SCRATCH/pga-eval-62733124
if [[ -f $candidate/CANDIDATE && -f $f50_reference/PASS ]]; then
    if cmp "$candidate/sorted.paf" "$f50_reference/sorted.paf" >"$root/f50_8node_cmp.txt"; then
        touch "$candidate/cross-verified"
    else
        echo "f50 eight-node PAF differs from the validated 256-rank result" >&2
    fi
fi
env | grep -E '^(PGA_|SLURM_JOB_ID=)' | sort >"$root/configuration"
python "$archive/jobs/report/inventory.py" "$archive/report/evaluation/trial_catalog.tsv" "$root/trials.tsv"
python "$archive/report/evaluation/make_figures.py" --manifest "$root/trials.tsv" --output "$root/fig"
cat "$root/fig/coverage.tsv"
touch PASS
