#!/bin/bash
#SBATCH -A m4341
#SBATCH -C cpu
#SBATCH -q regular
#SBATCH -N16
#SBATCH --ntasks-per-node=8
#SBATCH -c32
#SBATCH --exclusive
#SBATCH -t 00:25:00
#SBATCH -J pga-epoch-plan
#SBATCH -o %x.%j.log
set -eo pipefail
module load cpu
module unload darshan
set -u
export LC_ALL=C MPICH_GPU_SUPPORT_ENABLED=0 MPICH_ASYNC_PROGRESS=1 OMP_NUM_THREADS=1
producer_bytes=${1:-1073741824}
if [[ ! $producer_bytes =~ ^[1-9][0-9]*$ ]]; then
    echo "producer budget must be a positive byte count" >&2
    exit 2
fi
export PGA_SEED_KERNEL=spgemm PGA_FREQ=100 PGA_SEED_EPOCH_BYTES=$producer_bytes PGA_EPOCH_PLAN_ONLY=1
unset PGA_SEED_FILE_DIR PGA_SEED_ITEM_BYTES
root=$SCRATCH/pga-spgemm-$SLURM_JOB_ID
mkdir "$root"; cd "$root"
export PGA_SCRATCH_DIR=$PWD TMPDIR=$PWD
sha256sum -c "$PGA_BUILD/binary.sha256"; cp "$PGA_BUILD/build.txt" .
scontrol show job "$SLURM_JOB_ID" >placement.txt
[[ $SLURM_NTASKS == 128 ]]
srun --distribution=block:block --cpu-bind=cores bash -c 'echo "$SLURM_PROCID $(hostname)"' >ranks
env | grep -E '^(SLURM_(JOB_ID|JOB_NODELIST|NTASKS|CPUS_PER_TASK|TASKS_PER_NODE)|PGA_)' | sort >configuration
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
from itertools import groupby
hosts=[host for r,host in sorted((int(r),h) for r,h in (line.split() for line in Path("ranks").read_text().splitlines()))]
nodes=int(os.environ["SLURM_JOB_NUM_NODES"])
assert len(hosts)==128 and len(set(hosts))==nodes and all(len(list(g))==128//nodes for _,g in groupby(hosts))
epochs=int(re.search(r"\[bounded\] epochs=(\d+)",new)[1])
previous=None
for r,n,b in rows:
    records=[tuple(map(int,l.split())) for l in Path(f"epoch-bytes.rank{r}.tsv").read_text().splitlines()[1:]]
    bounds=[(i,first,end) for i,first,end,_ in records]
    assert len(bounds)==epochs and bounds[0][1]==0 and bounds[-1][2]==1700819
    assert all(i==k and lo<hi and (k==0 or lo==bounds[k-1][2]) for k,(i,lo,hi) in enumerate(bounds))
    assert previous is None or bounds==previous
    previous=bounds
    assert sum(l for *_,l in records)==13*int(n) and max(l for *_,l in records)==int(b)
assert not list(Path(".").glob("out.rank*.paf")) and "[seed-fill]" not in new
print(re.search(r"\[bounded\].*",new)[0])
print("PASS seeds",sum(baseline.values()),"max producer bytes",max(int(b) for r,n,b in rows))
PY
touch PASS
