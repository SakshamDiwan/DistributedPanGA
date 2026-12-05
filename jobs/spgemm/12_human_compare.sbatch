#!/bin/bash
#SBATCH -A m4341
#SBATCH -C cpu
#SBATCH -q debug
#SBATCH -N1
#SBATCH -n1
#SBATCH -t 00:10:00
#SBATCH -J pga-human-compare
#SBATCH -o %x.%j.log
set -eu
out=$SCRATCH/pga-spgemm-$SLURM_JOB_ID
mkdir "$out"; cd "$out"
sacct -XnP -j "$1,$2" -o JobID,State,ExitCode,Elapsed,NNodes >accounting
for id in "$1" "$2"; do
    d=$SCRATCH/pga-spgemm-$id
    if [[ -f "$d/PASS" ]]; then
        printf '%s ' "$id"; cat "$d/paf.sha256"
    else echo "Job $id lacks its full-run PASS marker"; fi
done
a=$SCRATCH/pga-spgemm-$1; b=$SCRATCH/pga-spgemm-$2
if [[ -f "$a/PASS" && -f "$b/PASS" ]]; then
    cmp "$a/sorted.paf" "$b/sorted.paf"
    wc -l <"$a/sorted.paf" >matched-lines
    touch paf-match
fi
