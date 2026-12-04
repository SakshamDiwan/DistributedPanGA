#!/bin/bash
#SBATCH -A m4341
#SBATCH -C cpu
#SBATCH -q regular
#SBATCH -N 16
#SBATCH --ntasks-per-node=8
#SBATCH -c 32
#SBATCH --exclusive
#SBATCH -t 03:00:00
#SBATCH -J pga-f100-count
#SBATCH -o %x.%j.log
set -eo pipefail
module load cpu
module unload darshan
set -u
export MPICH_GPU_SUPPORT_ENABLED=0 OMP_NUM_THREADS=1 LC_ALL=C
export PGA_COUNT_ONLY=1 PGA_FREQ=100 PGA_SEED_KERNEL=spgemm
unset PGA_ITEMS_PER_RANK PGA_EXCHANGE_ROUND_BYTES
repo=${PGA_REPO:-$HOME/pga-build/human-f100-feasibility}
binary=${PGA_COUNT_BIN:?provide an immutable built executable}
d=$SCRATCH/pga-spgemm-$SLURM_JOB_ID
mkdir "$d"; cd "$d"
export TMPDIR=$d PGA_SCRATCH_DIR=$d
case ${1:-human} in
 yeast) input=$SCRATCH/pga-fixtures/yeast/yeast7;;
 human) input=$SCRATCH/pga-fixtures/hsapiens90-chr6/hsapiens90_chr6
    [[ -s ${PGA_COUNT_GATE:?provide a passing validation log} ]]
    grep -q '^PASS ' "$PGA_COUNT_GATE"
    cmp "$(dirname "$PGA_COUNT_GATE")/binary.sha256" <(sha256sum "$binary")
    ;;
 *) exit 2;;
esac
[[ -s $input.1gdb ]]
sha256sum "$binary" >binary.sha256
cp "$(dirname "$binary")/build.txt" .
env | grep -E '^(SLURM_(JOB_ID|JOB_NODELIST|NTASKS|CPUS_PER_TASK|TASKS_PER_NODE)|PGA_|MPICH_GPU|OMP_)' | sort >configuration
printf '%s\n' "$input" >input
srun --distribution=block:block --cpu-bind=cores "$binary" "$input" >out 2>merge.err
grep '^\[feasibility\]' merge.err
if [[ ${1:-human} == yeast ]]; then
 old=${PGA_FULL_LOG:-$SCRATCH/pga-spgemm-62617331/yeast7-f100-r8/spgemm/merge.err}
 /usr/bin/python3.11 "$repo/jobs/human/compare_census.py" merge.err "$old" >validation
 cat validation
fi
