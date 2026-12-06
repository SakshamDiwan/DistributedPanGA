#!/bin/bash
#SBATCH -A m4341
#SBATCH -C cpu
#SBATCH -q regular
#SBATCH -N16
#SBATCH --ntasks-per-node=8
#SBATCH -c32
#SBATCH --exclusive
#SBATCH -t 12:00:00
#SBATCH -J pga-bounded-human
#SBATCH -o %x.%j.log
set -eo pipefail
module load cpu
module unload darshan
set -u
export PATH="$HOME/FASTGA:$PATH" LC_ALL=C OMP_NUM_THREADS=1 MPICH_GPU_SUPPORT_ENABLED=0 MPICH_ASYNC_PROGRESS=1
export PGA_FREQ=100 PGA_SHARED_RC=1 PGA_SEED_KERNEL=spgemm PGA_SEED_EPOCH_BYTES=${1:-1073741824} PGA_ALNTOPAF_TIMEOUT=3600
unset PGA_EPOCH_PLAN_ONLY PGA_SEED_FILE_DIR PGA_TRACE_QUEUE_RANGES PGA_PAIR_TASKS PGA_EXCHANGE_ROUND_BYTES
plan=${PGA_PLAN_DIR:?passing 16-node preflight}
controls=${PGA_CONTROLS:?immutable helper directory}
baseline=${PGA_32_DIR:?passing 32-node comparison}
[[ -f "$baseline/PASS" && -s "$baseline/sorted.paf" ]]
if [[ -n ${PGA_1G_DIR:-} ]]; then
    [[ -f "$PGA_1G_DIR/PASS" && -s "$PGA_1G_DIR/sorted.paf" ]]
fi
census=$SCRATCH/pga-spgemm-62637838/merge.err
input=$SCRATCH/pga-fixtures/hsapiens90-chr6/hsapiens90_chr6
[[ $SLURM_JOB_NUM_NODES == 16 && $SLURM_NTASKS == 128 && -s $input.1gdb ]]
root=$SCRATCH/pga-spgemm-$SLURM_JOB_ID
mkdir "$root"; cd "$root"
export TMPDIR=$root/tmp PGA_SCRATCH_DIR=$root/scratch PYTHONDONTWRITEBYTECODE=1
mkdir "$TMPDIR" "$PGA_SCRATCH_DIR"
python=/usr/bin/python3.11
cmp "$PGA_BUILD/build.txt" "$plan/build.txt"
sha256sum -c "$PGA_BUILD/binary.sha256"
cp "$PGA_BUILD/build.txt" .
part=$(scontrol show job "$SLURM_JOB_ID" -o | tr ' ' '\n' | sed -n 's/^Partition=//p')
limit=$(scontrol show partition "$part" -o | tr ' ' '\n' | sed -n 's/^MaxMemPerNode=//p')
"$python" "$controls/check_human_epochs.py" "$plan" "$census" --ceiling-mib "$limit" --producer-budget "$PGA_SEED_EPOCH_BYTES" >admission.json
PGA_SEED_ITEM_BYTES=$("$python" -c 'import json;print(json.load(open("admission.json"))["worker_bytes"])')
export PGA_SEED_ITEM_BYTES
showquota -N "$SCRATCH" -B -p >quota
df -B1 "$SCRATCH" >filesystem
"$python" - <<'PY'
from pathlib import Path
import shutil
from decimal import Decimal
row=next(x for x in Path("quota").read_text().splitlines() if x.startswith("pscratch|")).split("|")
if min(Decimal(row[2].removesuffix("B"))-Decimal(row[1].removesuffix("B")),shutil.disk_usage(".").free)<(1<<40): raise SystemExit("need 1 TiB of scratch headroom")
PY
env | grep -E '^(PGA_|MPICH_|OMP_|SLURM_(JOB_ID|JOB_NODELIST|NTASKS|CPUS_PER_TASK|TASKS_PER_NODE))' | sort >configuration
launch=(srun --distribution=block:block --cpu-bind=cores --kill-on-bad-exit=1)
"${launch[@]}" bash -c 'command -v ALNtoPAF >/dev/null && echo "$SLURM_PROCID $(hostname) $(taskset -pc $$)"' >placement
/usr/bin/time -o seconds -f %e "${launch[@]}" "$python" "$controls/run_guard.py" "$PGA_BUILD/pga-mpi-merge" "$input" >out 2>merge.err
"$python" "$controls/check_human_epochs.py" "$plan" "$census" --ceiling-mib "$limit" --producer-budget "$PGA_SEED_EPOCH_BYTES" --run "$root" >counts-match
files=(out.rank*.paf); [[ ${#files[@]} == 128 ]]
LC_ALL=C sort -S 4G --parallel=4 -T "$TMPDIR" "${files[@]}" >sorted.paf
[[ -s sorted.paf ]]
wc -l <sorted.paf >paf.lines
sha256sum sorted.paf >paf.sha256
cmp sorted.paf "$baseline/sorted.paf"
if [[ -n ${PGA_1G_DIR:-} ]]; then cmp sorted.paf "$PGA_1G_DIR/sorted.paf"; fi
touch paf-match
touch PASS
