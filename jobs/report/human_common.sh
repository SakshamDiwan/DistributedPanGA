# Sourced by batch jobs on Perlmutter. The scripts directory is an immutable archive.
module load cpu
module unload darshan
set -u
export LC_ALL=C PATH="$HOME/FASTGA:$PATH" OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export MPICH_GPU_SUPPORT_ENABLED=0 MPICH_ASYNC_PROGRESS=1 PGA_SHARED_RC=1 PGA_ALNTOPAF_TIMEOUT=3600
export PGA_SEED_KERNEL=spgemm PGA_FREQ=$1 PGA_SEED_EPOCH_BYTES=$2
unset PGA_EPOCH_PLAN_ONLY PGA_COUNT_ONLY PGA_SEED_FILE_DIR PGA_SEED_ITEM_BYTES PGA_QUEUE_PROFILE
unset PGA_TRACE_QUEUE_RANGES PGA_PAIR_TASKS PGA_EXCHANGE_ROUND_BYTES PGA_ITEMS_PER_RANK PGA_MEM_STAGE_RESET
nodes=$SLURM_JOB_NUM_NODES
ranks=$SLURM_NTASKS
[[ $ranks == $((nodes * 8)) && $SLURM_CPUS_PER_TASK == 32 ]]
root=$SCRATCH/pga-eval-$SLURM_JOB_ID
mkdir "$root"; cd "$root"
export TMPDIR=$root/tmp PGA_SCRATCH_DIR=$root/scratch
mkdir "$TMPDIR" "$PGA_SCRATCH_DIR"
fixture=$SCRATCH/pga-fixtures/hsapiens90-chr6/hsapiens90_chr6
[[ -s $fixture.1gdb ]]
python=/usr/bin/python3.11
report=$PGA_EVAL/jobs/report
guard=$PGA_EVAL/jobs/spgemm/run_guard.py
binary=$PGA_BUILD/pga-mpi-merge
sha256sum -c "$PGA_BUILD/binary.sha256"
cp "$PGA_BUILD"/{build.txt,binary.sha256} .
scontrol show job "$SLURM_JOB_ID" >allocation
part=$(scontrol show job "$SLURM_JOB_ID" -o | tr ' ' '\n' | sed -n 's/^Partition=//p')
ceiling=$(scontrol show partition "$part" -o | tr ' ' '\n' | sed -n 's/^MaxMemPerNode=//p')
[[ $ceiling =~ ^[1-9][0-9]*$ ]]
showquota -N "$SCRATCH" -B -p >quota
df -B1 "$SCRATCH" >filesystem
"$python" - <<'PY'
from decimal import Decimal
from pathlib import Path
from shutil import disk_usage
p = next(s for s in Path("quota").read_text().splitlines() if s.startswith("pscratch|")).split("|")
if min(Decimal(p[2].removesuffix("B")) - Decimal(p[1].removesuffix("B")), disk_usage(".").free) < 1 << 40:
    raise SystemExit("need 1 TiB of scratch headroom")
PY
launch=(srun --kill-on-bad-exit=1 --distribution=block:block --cpu-bind=cores)
"${launch[@]}" bash -c 'command -v ALNtoPAF >/dev/null && echo "$SLURM_PROCID $(hostname) $(taskset -pc $$)"' >placement
sha256sum "$fixture.1gdb" "$(command -v ALNtoPAF)" >input-tools.sha256
env | grep -E '^(PGA_|MPICH_|OMP_|SLURM_(JOB_ID|JOB_NODELIST|NTASKS|CPUS_PER_TASK|TASKS_PER_NODE))' | sort >configuration
