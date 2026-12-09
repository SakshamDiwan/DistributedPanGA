#!/bin/bash
#SBATCH -A m4341
#SBATCH -C cpu
#SBATCH -q debug
#SBATCH -N2
#SBATCH --ntasks-per-node=4
#SBATCH -c64
#SBATCH -t 00:15:00
#SBATCH --exclusive
#SBATCH -J pga-ranges
#SBATCH -o %x.%j.log
set -eo pipefail
module load cpu
module unload darshan
set -u
export LC_ALL=C MPICH_GPU_SUPPORT_ENABLED=0 MPICH_ASYNC_PROGRESS=1 OMP_NUM_THREADS=1
export PGA_FREQ=50 PGA_SHARED_RC=1 PGA_TRACE_QUEUE_RANGES=1 PATH=$HOME/FASTGA:$PATH
unset PGA_EPOCH_PLAN_ONLY PGA_SEED_FILE_DIR PGA_SEED_ITEM_BYTES
root=$SCRATCH/pga-spgemm-$SLURM_JOB_ID
mkdir "$root"; cd "$root"
export TMPDIR=$root
sha256sum -c "$PGA_BUILD/binary.sha256"
cp "$PGA_BUILD/build.txt" .
scontrol show job "$SLURM_JOB_ID" >placement.txt
for mode in native 32 64; do (
    mkdir "$mode"; cd "$mode"
    export PGA_SCRATCH_DIR=$PWD
    if [[ $mode == native ]]; then unset PGA_SEED_EPOCH_BYTES PGA_SEED_KERNEL
    else export PGA_SEED_EPOCH_BYTES=$((mode*1048576)) PGA_SEED_KERNEL=spgemm; fi
    /usr/bin/time -o seconds -f %e srun --kill-on-bad-exit=1 --distribution=block:block --cpu-bind=cores \
        "$PGA_BUILD/pga-mpi-merge" "$SCRATCH/pga-fixtures/yeast/yeast7" >out 2>merge.err
    pafs=(out.rank*.paf); [[ ${#pafs[@]} == 8 ]]
    sort -T "$PWD" "${pafs[@]}" >sorted.paf
    cmp sorted.paf "$SCRATCH/pga-spgemm-62617329/yeast7-f50.reference.paf"
    for r in {0..7}; do
        f=queue-ranges.rank$r.tsv
        [[ -s $f ]]
        sort "$f" >"$f.sorted"
        if [[ $mode != native ]]; then cmp "$f.sorted" "$root/native/$f.sorted"; fi
    done
    touch PASS
); done
touch PASS
