#!/bin/bash
#SBATCH -A m4341
#SBATCH -C cpu
#SBATCH -q debug
#SBATCH -N2
#SBATCH --ntasks-per-node=4
#SBATCH -c64
#SBATCH --exclusive
#SBATCH -t 00:20:00
#SBATCH -J pga-seed-providers
#SBATCH -o %x.%j.log
set -eo pipefail
module load cpu
module unload darshan
set -u
export LC_ALL=C PATH="$HOME/FASTGA:$PATH" OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export MPICH_GPU_SUPPORT_ENABLED=0 MPICH_ASYNC_PROGRESS=1 PGA_SHARED_RC=1 PGA_MEM_STAGE_RESET=1
export PGA_PROFILE_CLEANUP=1 PGA_TRACE_QUEUE_RANGES=1
unset PGA_EPOCH_PLAN_ONLY PGA_SEED_FILE_DIR PGA_PAIR_TASKS PGA_EXCHANGE_ROUND_BYTES
root=$SCRATCH/pga-spgemm-$SLURM_JOB_ID
mkdir "$root"; cd "$root"
build=${PGA_BUILD:?immutable build directory}
controls=${PGA_CONTROLS:?immutable validation scripts directory}
sha256sum -c "$build/binary.sha256"
cp "$build/build.txt" .
scontrol show job "$SLURM_JOB_ID" >allocation
env | grep -E '^(PGA_|MPICH_|OMP_|SLURM_(JOB_ID|JOB_NODELIST|NTASKS|CPUS_PER_TASK))' | sort >configuration
python=/usr/bin/python3.11

run() (
    name=$1; stem=$2; ranks=$3; frequency=$4; budget=$5; worker=$6
    reference=$SCRATCH/pga-spgemm-62711840/upstream/$name/sorted.paf
    launch=(srun --kill-on-bad-exit=1 --distribution=block:block --cpu-bind=cores
            -N2 -n "$ranks" --ntasks-per-node="$((ranks / 2))" -c "$SLURM_CPUS_PER_TASK")
    mkdir "$name"; cd "$name"
    "${launch[@]}" bash -c 'command -v ALNtoPAF >/dev/null && echo "$SLURM_PROCID $(hostname) $(taskset -pc $$)"' >placement
    for mode in fastga-rma spgemm-rma spgemm-bounded fastga-bounded; do (
        export PGA_FREQ=$frequency PGA_SEED_KERNEL=${mode%-*}
        if [[ $mode == *-bounded ]]; then
            budget_for_check=$budget
            export PGA_SEED_EPOCH_BYTES=$budget PGA_SEED_ITEM_BYTES=$worker
        else
            budget_for_check=9223372036854775807
            unset PGA_SEED_EPOCH_BYTES PGA_SEED_ITEM_BYTES
        fi
        mkdir "$mode"; cd "$mode"
        export TMPDIR=$PWD PGA_SCRATCH_DIR=$PWD
        /usr/bin/time -f %e -o seconds "${launch[@]}" "$build/pga-mpi-merge" "$stem" >out 2>merge.err
        files=(out.rank*.paf); [[ ${#files[@]} == "$ranks" ]]
        sort -T "$PWD" -S 1G "${files[@]}" >sorted.paf
        cmp sorted.paf "$reference"
        sha256sum sorted.paf >paf.sha256
        for ((r = 0; r < ranks; r++)); do
            sort "queue-ranges.rank$r.tsv" >"ranges.$r"
            if [[ $mode != fastga-rma ]]; then cmp "ranges.$r" "../fastga-rma/ranges.$r"; fi
        done
        if [[ $mode != fastga-rma ]]; then
            "$python" "$controls/check_epochs.py" merge.err ../fastga-rma/merge.err "$budget_for_check" >validation
        fi
        touch PASS
    ); done
)
run small6 "$SCRATCH/pga-spgemm-62614166/input/small6" 2 10 32768 1048576
run yeast7 "$SCRATCH/pga-fixtures/yeast/yeast7" 8 100 67108864 16777216
touch PASS
