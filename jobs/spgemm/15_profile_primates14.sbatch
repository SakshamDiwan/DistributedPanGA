#!/bin/bash
#SBATCH -A m4341
#SBATCH -C cpu
#SBATCH -q regular
#SBATCH -N2
#SBATCH --ntasks-per-node=16
#SBATCH -c16
#SBATCH --exclusive
#SBATCH -t 01:15:00
#SBATCH -J pga-pr14-profile
#SBATCH -o %x.%j.log
set -eo pipefail
module load cpu
module unload darshan
set -u
export LC_ALL=C PATH="$HOME/FASTGA:$PATH" PGA_SEED_KERNEL=spgemm PGA_FREQ=10 PGA_SHARED_RC=1
export PGA_PROFILE_CLEANUP=1 PGA_MEM_STAGE_RESET=1 MPICH_ASYNC_PROGRESS=1 MPICH_GPU_SUPPORT_ENABLED=0 OMP_NUM_THREADS=1
unset PGA_EPOCH_PLAN_ONLY PGA_TRACE_QUEUE_RANGES PGA_SEED_FILE_DIR PGA_PAIR_TASKS PGA_EXCHANGE_ROUND_BYTES
root=$SCRATCH/pga-spgemm-$SLURM_JOB_ID
mkdir "$root"; cd "$root"
export TMPDIR=$root
sha256sum -c "${PGA_BUILD:?}/binary.sha256"
cp "$PGA_BUILD/build.txt" .
scontrol show job "$SLURM_JOB_ID" >allocation
launch=(srun --kill-on-bad-exit=1 --distribution=block:block --cpu-bind=cores)
"${launch[@]}" bash -c 'command -v ALNtoPAF >/dev/null && echo "$SLURM_PROCID $(hostname) $(taskset -pc $$)"' >placement
dataset=$SCRATCH/pga-fixtures/primates14-chr6
for mode in rma 128 512; do (
    mkdir "$mode"; cd "$mode"
    export PGA_SCRATCH_DIR=$PWD
    if [[ $mode == rma ]]; then unset PGA_SEED_EPOCH_BYTES PGA_SEED_ITEM_BYTES
    else export PGA_SEED_EPOCH_BYTES=$((mode << 20)) PGA_SEED_ITEM_BYTES=2147483648
    fi
    /usr/bin/time -f %e -o seconds "${launch[@]}" "$PGA_BUILD/pga-mpi-merge" "$dataset/primates14_chr6" >out 2>merge.err
    files=(out.rank*.paf); [[ ${#files[@]} == 32 ]]
    sort -S 2G "${files[@]}" >sorted.paf
    cmp sorted.paf "$dataset/gold.fixed.sorted.paf"
    sha256sum sorted.paf >paf.sha256
    if [[ $mode != rma ]]; then
        /usr/bin/python3.11 "$HOME/pga-jobs/spgemm/check_epochs.py" merge.err ../rma/merge.err "$PGA_SEED_EPOCH_BYTES" >validation
    fi
    touch PASS
); done
touch PASS
