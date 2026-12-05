#!/bin/bash
#SBATCH -A m4341
#SBATCH -C cpu
#SBATCH -q debug
#SBATCH -N1
#SBATCH -n1
#SBATCH -t 00:03:00
#SBATCH -J pga-f100-summary
#SBATCH -o %x.%j.log
set -eu
d=$SCRATCH/pga-spgemm-$SLURM_JOB_ID
mkdir "$d"
/usr/bin/python3.11 "$HOME/pga-jobs/human/summarize_full.py" "$@" >"$d/results.jsonl"
cat "$d/results.jsonl"
