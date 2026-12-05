#!/bin/bash
#SBATCH -A m4341
#SBATCH -C cpu
#SBATCH -q debug
#SBATCH -N8
#SBATCH --ntasks-per-node=16
#SBATCH -c16
#SBATCH --exclusive
#SBATCH -t 00:25:00
#SBATCH -J pga-epoch-plan
#SBATCH -o %x.%j.log
set -eo pipefail
module load cpu
module unload darshan
set -u
export LC_ALL=C MPICH_GPU_SUPPORT_ENABLED=0 MPICH_ASYNC_PROGRESS=1 OMP_NUM_THREADS=1
export PGA_SEED_KERNEL=spgemm PGA_FREQ=100 PGA_SEED_EPOCH_BYTES=1073741824 PGA_EPOCH_PLAN_ONLY=1
unset PGA_SEED_FILE_DIR PGA_SEED_ITEM_BYTES
root=$SCRATCH/pga-spgemm-$SLURM_JOB_ID
mkdir "$root"; cd "$root"
export PGA_SCRATCH_DIR=$PWD TMPDIR=$PWD
sha256sum -c "$PGA_BUILD/binary.sha256"; cp "$PGA_BUILD/build.txt" .
scontrol show job "$SLURM_JOB_ID" >placement.txt
srun --distribution=block:block --cpu-bind=cores --kill-on-bad-exit=1 "$PGA_BUILD/pga-mpi-merge" \
  "$SCRATCH/pga-fixtures/hsapiens90-chr6/hsapiens90_chr6" >out 2>merge.err
/usr/bin/python3.11 - <<'PY'
from pathlib import Path
import os,re
old=(Path(os.environ["SCRATCH"])/"pga-spgemm-62637838/merge.err").read_text()
new=Path("merge.err").read_text()
baseline={int(r):int(n) for r,n in re.findall(r"\[producer\] rank=(\d+) .*? seeds=(\d+)",old)}
rows=re.findall(r"\[epoch-plan\] rank=(\d+) seeds=(\d+) peak_producer_bytes=(\d+)",new)
assert len(rows)==len(baseline)==128 and baseline=={int(r):int(n) for r,n,b in rows}
assert max(int(b) for r,n,b in rows)<=int(os.environ["PGA_SEED_EPOCH_BYTES"])
assert not list(Path(".").glob("out.rank*.paf")) and "[seed-fill]" not in new
print(re.search(r"\[bounded\].*",new)[0])
print("PASS seeds",sum(baseline.values()),"max producer bytes",max(int(b) for r,n,b in rows))
PY
touch PASS
