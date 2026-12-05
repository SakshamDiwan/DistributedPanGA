#!/bin/bash
#SBATCH --account=m4341
#SBATCH --constraint=cpu
#SBATCH --qos=debug
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=64
#SBATCH --exclusive
#SBATCH --time=00:30:00
#SBATCH --job-name=pga-seed-store
#SBATCH --output=%x.%j.log
set -eo pipefail
module load cpu
module unload darshan
set -u
export PATH="$HOME/FASTGA:$PATH" MPICH_GPU_SUPPORT_ENABLED=0 MPICH_ASYNC_PROGRESS=1
export LC_ALL=C OMP_NUM_THREADS=1 PGA_SEED_KERNEL=spgemm PGA_SHARED_RC=1 PGA_MEM_STAGE_RESET=1
unset PGA_PAIR_TASKS PGA_SEED_FILE_DIR PGA_SEED_ITEM_BYTES
root="$SCRATCH/pga-spgemm-$SLURM_JOB_ID"
bin="${PGA_BUILD:?}/pga-mpi-merge"
mkdir "$root"; cd "$root"
sha256sum -c "$PGA_BUILD/binary.sha256"
cp "$PGA_BUILD/build.txt" .
scontrol show job "$SLURM_JOB_ID" > placement.txt
srun --cpu-bind=cores bash -c 'echo "$SLURM_PROCID $(hostname) $(taskset -pc $$) $(command -v ALNtoPAF)"' >> placement.txt
small=${PGA_SMALL_STEM:-$SCRATCH/pga-spgemm-62614166/input/small6}
yeast=${PGA_YEAST_STEM:-$SCRATCH/pga-fixtures/yeast/yeast7}
small_gold=${PGA_SMALL_REF:-$SCRATCH/pga-spgemm-62614166/small6-f10.reference.paf}
yeast_gold=${PGA_YEAST_REF:-$SCRATCH/pga-spgemm-62617331/yeast7-f100.reference.paf}

run_item_test() (
    local label=$1 ranks=$2 stem=$3 ref=$4 store=$5 budget=$6
    export PGA_FREQ=$7
    mkdir "$root/$label"; cd "$root/$label"
    export PGA_SCRATCH_DIR=$PWD
    if [[ $store == file ]]; then export PGA_SEED_FILE_DIR=$PWD PGA_SEED_ITEM_BYTES=$budget; fi
    command=(srun --kill-on-bad-exit=1 --cpu-bind=cores -N2 -n "$ranks"
             --ntasks-per-node="$((ranks/2))" -c "$SLURM_CPUS_PER_TASK" "$bin" "$stem")
    if [[ $budget == 1 ]]; then
        if "${command[@]}" >stdout 2>merge.err; then echo "oversize item accepted" >&2; exit 1; fi
        grep -Eq 'seed item .* needs [0-9]+ bytes, limit 1$' merge.err
    else
        /usr/bin/time -o seconds -f %e "${command[@]}" >stdout 2>merge.err
        files=(out.rank*.paf)
        [[ ${#files[@]} == "$ranks" ]]
        sort -S 1G -T "$PWD" "${files[@]}" > sorted.paf
        cmp "$ref" sorted.paf
        sha256sum sorted.paf > paf.sha256
        sed -nE 's/^\[seed-fill\] rank=([0-9]+) fill_s=[^ ]+ tasks=([0-9]+) seeds=([0-9]+)$/\1 \2 \3/p' merge.err | sort -n > counts
        [[ $(wc -l <counts) == "$ranks" ]]
    fi
    touch PASS
)
run_item_test small6-file 2 "$small" "$small_gold" file 1048576 10
run_item_test small6-limit 2 "$small" "$small_gold" file 1 10
run_item_test yeast7-rma 8 "$yeast" "$yeast_gold" rma 0 100
run_item_test yeast7-file 8 "$yeast" "$yeast_gold" file 16777216 100
cmp yeast7-rma/counts yeast7-file/counts
cmp yeast7-rma/sorted.paf yeast7-file/sorted.paf
touch PASS
