#!/bin/bash
#SBATCH -A m4341
#SBATCH -C cpu
#SBATCH -q debug
#SBATCH -N2
#SBATCH --ntasks-per-node=4
#SBATCH -c64
#SBATCH --exclusive
#SBATCH -t 00:25:00
#SBATCH -J pga-epochs
#SBATCH -o %x.%j.log
set -eo pipefail
module load cpu
module unload darshan
set -u
export LC_ALL=C PATH="$HOME/FASTGA:$PATH" OMP_NUM_THREADS=1
export MPICH_GPU_SUPPORT_ENABLED=0 MPICH_ASYNC_PROGRESS=1 PGA_SHARED_RC=1 PGA_SEED_KERNEL=spgemm
export PGA_MEM_STAGE_RESET=1
unset PGA_SEED_FILE_DIR PGA_PAIR_TASKS PGA_EXCHANGE_ROUND_BYTES
root=$SCRATCH/pga-spgemm-$SLURM_JOB_ID
mkdir "$root"; cd "$root"
binary=${PGA_BUILD:?}/pga-mpi-merge
cp "$PGA_BUILD/build.txt" .
sha256sum -c "$PGA_BUILD/binary.sha256"
scontrol show job "$SLURM_JOB_ID" >placement.txt
export TMPDIR=$root
run() (
    label=$1; nodes=$2; ranks=$3; input=$4; ref=$5; baseline=$6
    export PGA_FREQ=$7 PGA_SEED_EPOCH_BYTES=$8 PGA_SEED_ITEM_BYTES=$9
    mkdir "$label"; cd "$label"
    export PGA_SCRATCH_DIR=$PWD
    /usr/bin/time -o seconds -f %e srun --kill-on-bad-exit=1 -N "$nodes" -n "$ranks" \
        --ntasks-per-node="$((ranks/nodes))" -c "$SLURM_CPUS_PER_TASK" \
        --distribution=block:block --cpu-bind=cores "$binary" "$input" >stdout 2>merge.err
    pafs=(out.rank*.paf); [[ ${#pafs[@]} == "$ranks" ]]
    sort -T "$PWD" -S 2G "${pafs[@]}" >sorted.paf
    cmp sorted.paf "$ref"
    sha256sum sorted.paf >paf.sha256
    /usr/bin/python3.11 "$HOME/pga-jobs/spgemm/check_epochs.py" merge.err "$baseline/merge.err" "$PGA_SEED_EPOCH_BYTES" >validation
    cat validation
    touch PASS
)
case ${1:-fixtures} in
fixtures)
    run small6 2 2 "$SCRATCH/pga-spgemm-62614166/input/small6" "$SCRATCH/pga-spgemm-62614166/small6-f10.reference.paf" "$SCRATCH/pga-spgemm-62634079/small6-file" 10 32768 1048576
    run yeast7 2 8 "$SCRATCH/pga-fixtures/yeast/yeast7" "$SCRATCH/pga-spgemm-62617331/yeast7-f100.reference.paf" "$SCRATCH/pga-spgemm-62634079/yeast7-rma" 100 33554432 16777216;;
primates4|primates14)
    data=$1
    if [[ $data == primates4 ]]; then nodes=1; ranks=16; j=62617333; else nodes=2; ranks=32; j=62617336; fi
    run "$data" "$nodes" "$ranks" "$SCRATCH/pga-fixtures/$data-chr6/${data}_chr6" "$SCRATCH/pga-fixtures/$data-chr6/gold.fixed.sorted.paf" "$SCRATCH/pga-spgemm-$j/$data-f10-r$ranks/spgemm" 10 134217728 2147483648;;
*) exit 2;;
esac
touch PASS
