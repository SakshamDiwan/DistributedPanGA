#!/bin/bash
#SBATCH -A m4341
#SBATCH -C cpu
#SBATCH -q debug
#SBATCH -N1
#SBATCH -n2
#SBATCH -c128
#SBATCH --exclusive
#SBATCH -t 00:08:00
#SBATCH -J pga-epoch-sanitize
#SBATCH -o %x.%j.log
set -eo pipefail
module load cpu
module unload darshan
set -u
export LC_ALL=C OMP_NUM_THREADS=1 MPICH_ASYNC_PROGRESS=1 MPICH_GPU_SUPPORT_ENABLED=0 PATH=$HOME/FASTGA:$PATH
export PGA_SEED_KERNEL=spgemm PGA_SEED_EPOCH_BYTES=32768 PGA_SEED_ITEM_BYTES=16777216 PGA_FREQ=10
unset PGA_EPOCH_PLAN_ONLY PGA_SEED_FILE_DIR PGA_TRACE_QUEUE_RANGES
export ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=0
d=$SCRATCH/pga-spgemm-$SLURM_JOB_ID
mkdir "$d"; cd "$d"
export TMPDIR=$PWD PGA_SCRATCH_DIR=$PWD
sha256sum -c "$PGA_SAN_BUILD/binary.sha256"; cp "$PGA_SAN_BUILD/build.txt" .
srun --kill-on-bad-exit=1 --cpu-bind=cores "$PGA_SAN_BUILD/pga-mpi-merge-asan" "$SCRATCH/pga-spgemm-62614166/input/small6" >out 2>merge.err
# Collect distinct recoverable UBSan findings in one run; any finding fails the gate.
if grep -E 'runtime error:|ERROR: AddressSanitizer|AddressSanitizer:DEADLYSIGNAL' merge.err; then exit 1; fi
files=(out.rank*.paf); [[ ${#files[@]} == 2 ]]
sort "${files[@]}" >sorted.paf
cmp "$SCRATCH/pga-spgemm-62614166/small6-f10.reference.paf" sorted.paf
touch PASS
