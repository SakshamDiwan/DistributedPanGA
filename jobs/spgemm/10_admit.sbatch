#!/bin/bash
#SBATCH -A m4341
#SBATCH -C cpu
#SBATCH -q debug
#SBATCH -N1
#SBATCH -n1
#SBATCH -t 00:03:00
#SBATCH -J pga-bounded-admit
#SBATCH -o %x.%j.log
set -eu
d=$SCRATCH/pga-spgemm-$SLURM_JOB_ID
mkdir "$d"
limit=$(scontrol show partition regular_milan_ss11 -o | tr ' ' '\n' | sed -n 's/^MaxMemPerNode=//p')
cmp "$PGA_PLAN_DIR/build.txt" "$PGA_BUILD/build.txt"
sha256sum -c "$PGA_BUILD/binary.sha256"
/usr/bin/python3.11 "$PGA_CONTROLS/check_human_epochs.py" "$PGA_PLAN_DIR" "$SCRATCH/pga-spgemm-62637838/merge.err" --ceiling-mib "$limit" >"$d/admission.json"
cat "$d/admission.json"
touch "$d/PASS"
