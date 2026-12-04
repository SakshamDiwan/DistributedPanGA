#!/bin/bash
#SBATCH -A m4341
#SBATCH -C cpu
#SBATCH -q debug
#SBATCH -N 1
#SBATCH --ntasks-per-node=4
#SBATCH -c 64
#SBATCH -t 00:20:00
#SBATCH -J pga-review
#SBATCH -o %x.%j.log
set -eo pipefail
module load cpu
module unload darshan
set -u
export MPICH_GPU_SUPPORT_ENABLED=0 PATH="$HOME/FASTGA:$PATH" LC_ALL=C
repo=${PGA_REPO:-$HOME/pga-build/spgemm}
stream=${PGA_STREAM_REPO:-}
d="$SCRATCH/pga-spgemm-$SLURM_JOB_ID"; mkdir "$d"; cd "$d"
export TMPDIR=$d PGA_SCRATCH_DIR=$d
git -C "$repo" rev-parse HEAD > revision
modes=(default spgemm)
if [[ -n $stream ]]; then
 git -C "$stream" rev-parse HEAD > streaming-revision
 modes+=(file empty-file)
fi
export RANK_COUNTS="1 2 4"
make -C "$repo" CC=cc test-mpi >mpi.log 2>&1
input=${PGA_SMALL_STEM:-$SCRATCH/pga-spgemm-62614166/input/small6}
ref=${PGA_SMALL_REF:-$SCRATCH/pga-spgemm-62614166/small6-f10.reference.paf}
for mode in "${modes[@]}"; do
 mkdir "$d/$mode"; cd "$d/$mode"
 unset PGA_SEED_KERNEL PGA_SEED_FILE_DIR PGA_SEED_ITEM_BYTES
 binary=$repo/pga-mpi-merge
 export PGA_FREQ=10
 if [[ $mode != default ]]; then export PGA_SEED_KERNEL=spgemm; fi
 if [[ $mode == *file ]]; then binary=$stream/pga-mpi-merge; export PGA_SEED_FILE_DIR=$PWD; fi
 if [[ $mode == empty-file ]]; then export PGA_FREQ=2; fi
 srun -n4 -c64 --cpu-bind=cores "$binary" "$input" >out 2>merge.err
 files=(out.rank*.paf); [[ ${#files[@]} == 4 ]]
 sort "${files[@]}" >sorted.paf
 if [[ $mode == empty-file ]]; then
    [[ ! -s sorted.paf ]]
    [[ $(grep -cE '^\[seed-fill\].* tasks=0 seeds=0$' merge.err) == 4 ]]
 else
    cmp sorted.paf "$ref"
 fi
done
touch "$d/PASS"
