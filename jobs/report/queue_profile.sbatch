#!/bin/bash
#SBATCH -A m4341
#SBATCH -C cpu
#SBATCH -q debug
#SBATCH -N2
#SBATCH --ntasks-per-node=4
#SBATCH -c64
#SBATCH --exclusive
#SBATCH -t 00:12:00
#SBATCH -J pga-final-profile
#SBATCH -o %x.%j.log
set -eo pipefail
module load cpu
module unload darshan
set -u
export LC_ALL=C PATH="$HOME/FASTGA:$PATH" OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export MPICH_GPU_SUPPORT_ENABLED=0 MPICH_ASYNC_PROGRESS=1 PGA_SHARED_RC=1 PGA_MEM_STAGE_RESET=1
export PGA_SEED_KERNEL=spgemm PGA_SEED_EPOCH_BYTES=67108864 PGA_SEED_ITEM_BYTES=16777216
unset PGA_EPOCH_PLAN_ONLY PGA_SEED_FILE_DIR PGA_PAIR_TASKS PGA_TRACE_QUEUE_RANGES PGA_EXCHANGE_ROUND_BYTES
root=$SCRATCH/pga-eval-$SLURM_JOB_ID
mkdir "$root"; cd "$root"
sha256sum -c "$PGA_BUILD/binary.sha256"
cp "$PGA_BUILD"/{build.txt,binary.sha256} .
scontrol show job "$SLURM_JOB_ID" >allocation
launch=(srun --kill-on-bad-exit=1 --distribution=block:block --cpu-bind=cores)
"${launch[@]}" bash -c 'command -v ALNtoPAF >/dev/null && echo "$SLURM_PROCID $(hostname) $(taskset -pc $$)"' >placement
input=$SCRATCH/pga-fixtures/yeast/yeast7
for f in 50 100; do (
    export PGA_FREQ=$f
    if [[ $f == 50 ]]; then ref=$SCRATCH/pga-spgemm-62617329/yeast7-f50.reference.paf
    else ref=$SCRATCH/pga-spgemm-62711840/upstream/yeast7/sorted.paf; fi
    mkdir "f$f"; cd "f$f"
    arms=(off on)
    if [[ ${1:-1} == 2 ]]; then arms=(on off); fi
    for mode in "${arms[@]}"; do (
        mkdir "$mode"; cd "$mode"
        export TMPDIR=$PWD PGA_SCRATCH_DIR=$PWD
        unset PGA_QUEUE_PROFILE PGA_PROFILE_CLEANUP
        if [[ $mode == on ]]; then export PGA_QUEUE_PROFILE=1 PGA_PROFILE_CLEANUP=1; fi
        env | grep -E '^(PGA_|MPICH_|OMP_|SLURM_(JOB_ID|JOB_NODELIST|NTASKS|CPUS_PER_TASK))' | sort >configuration
        /usr/bin/time -f %e -o seconds "${launch[@]}" "$PGA_BUILD/pga-mpi-merge" "$input" >out 2>merge.err
        files=(out.rank*.paf); [[ ${#files[@]} == 8 ]]
        sort -S 1G "${files[@]}" >sorted.paf
        cmp sorted.paf "$ref"
        sha256sum sorted.paf >paf.sha256
        printf '%s\n' "$ref" >reference.path
        touch PASS
    ); done
    cmp off/sorted.paf on/sorted.paf
); done
touch PASS
