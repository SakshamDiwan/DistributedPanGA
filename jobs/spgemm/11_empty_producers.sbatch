#!/bin/bash
#SBATCH -A m4341
#SBATCH -C cpu
#SBATCH -q debug
#SBATCH -N1
#SBATCH --ntasks-per-node=32
#SBATCH -c8
#SBATCH --exclusive
#SBATCH -t 00:08:00
#SBATCH -J pga-empty-producers
#SBATCH -o %x.%j.log
set -eo pipefail
module load cpu
module unload darshan
set -u
export LC_ALL=C PATH=$HOME/FASTGA:$PATH MPICH_GPU_SUPPORT_ENABLED=0 MPICH_ASYNC_PROGRESS=1 OMP_NUM_THREADS=1
export PGA_FREQ=3 PGA_TRACE_QUEUE_RANGES=1
unset PGA_EPOCH_PLAN_ONLY PGA_SEED_FILE_DIR PGA_SEED_ITEM_BYTES
root=$SCRATCH/pga-spgemm-$SLURM_JOB_ID
mkdir "$root"; cd "$root"; export TMPDIR=$root
sha256sum -c "$PGA_BUILD/binary.sha256"; cp "$PGA_BUILD/build.txt" .
/usr/bin/python3.11 - <<'PY'
import random
from pathlib import Path
rng=random.Random(751)
def seq(n): return "".join(rng.choice("ACGT") for _ in range(n))
short=seq(52)
seqs=[short,short]+[seq(256) for _ in range(16)]
Path("mixed.fa").write_text("".join(f">c{i}\n{s}\n" for i,s in enumerate(seqs)))
PY
FAtoGDB mixed.fa && GIXmake -T2 mixed
for mode in native epoch; do (
  mkdir "$mode"; cd "$mode"; export PGA_SCRATCH_DIR=$PWD
  if [[ $mode == native ]]; then unset PGA_SEED_KERNEL PGA_SEED_EPOCH_BYTES
  else export PGA_SEED_KERNEL=spgemm PGA_SEED_EPOCH_BYTES=33554432; fi
  srun --kill-on-bad-exit=1 --cpu-bind=cores "$PGA_BUILD/pga-mpi-merge" "$root/mixed" >out 2>merge.err
  files=(out.rank*.paf); [[ ${#files[@]} == 32 ]]; sort "${files[@]}" >sorted.paf
  for r in {0..31}; do sort queue-ranges.rank$r.tsv >range.$r; done
); done
cmp native/sorted.paf epoch/sorted.paf
for r in {0..31}; do cmp native/range.$r epoch/range.$r; done
/usr/bin/python3.11 - <<'PY'
import re
from pathlib import Path
def totals(mode):
    v={}
    for r,n in re.findall(r"\[seed-fill\] rank=(\d+) fill_s=\S+ tasks=\d+ seeds=(\d+)",Path(mode,"merge.err").read_text()):
        v[r]=v.get(r,0)+int(n)
    return v
v=totals("native")
assert v==totals("epoch") and len(v)==32 and min(v.values())==0 and max(v.values())>0
print("PASS seeds",sum(v.values()),"empty producers",list(v.values()).count(0))
PY
touch PASS
