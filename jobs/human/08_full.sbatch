#!/bin/bash
#SBATCH -A m4341
#SBATCH -C cpu
#SBATCH -q regular
#SBATCH -N 32
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=64
#SBATCH --exclusive
#SBATCH -t 12:00:00
#SBATCH -J pga-f100-full
#SBATCH -o %x.%j.log
set -eo pipefail
module load cpu
module unload darshan
set -u
repo=${PGA_REPO:-$HOME/pga-build/human-f100-feasibility}
count=${PGA_CENSUS_DIR:-$SCRATCH/pga-spgemm-62637838}
binary=${PGA_FULL_BIN:?set immutable production binary}
scripts=$repo/jobs/human
nodes=$SLURM_JOB_NUM_NODES
[[ $SLURM_NTASKS == 128 && -x $binary ]]
input=$SCRATCH/pga-fixtures/hsapiens90-chr6/hsapiens90_chr6
grep -Fxq "$input" "$count/input"
grep -Fxq 'PGA_FREQ=100' "$count/configuration"
[[ -s $count/merge.err && -s $input.1gdb ]]
export PATH=$HOME/FASTGA:$PATH LC_ALL=C OMP_NUM_THREADS=1 MPICH_GPU_SUPPORT_ENABLED=0 MPICH_ASYNC_PROGRESS=1
export PGA_SHARED_RC=1 PGA_FREQ=100 PGA_ALNTOPAF_TIMEOUT=3600 PYTHONDONTWRITEBYTECODE=1
unset PGA_COUNT_ONLY PGA_SEED_FILE_DIR PGA_SEED_ITEM_BYTES PGA_EXCHANGE_ROUND_BYTES
root=$SCRATCH/pga-spgemm-$SLURM_JOB_ID
mkdir "$root"; cd "$root"
export TMPDIR=$root/tmp PGA_SCRATCH_DIR=$root/scratch
mkdir "$TMPDIR" "$PGA_SCRATCH_DIR"
part=$(scontrol show job "$SLURM_JOB_ID" -o | tr ' ' '\n' | sed -n 's/^Partition=//p')
limit=$(scontrol show partition "$part" -o | tr ' ' '\n' | sed -n 's/^MaxMemPerNode=//p')
[[ $limit =~ ^[1-9][0-9]*$ ]]
python=/usr/bin/python3.11
"$python" "$scripts/placement.py" "$count/merge.err" "$nodes" --gate-mib "$limit" --tables projections >gate.json
case ${1:-spgemm} in
  spgemm|fastga) export PGA_SEED_KERNEL=${1:-spgemm};;
  file)
    export PGA_SEED_KERNEL=spgemm PGA_SEED_FILE_DIR=$root/producer
    PGA_SEED_ITEM_BYTES=$("$python" -c 'import json;print(json.load(open("gate.json"))["census"]["max_item_bytes"])')
    export PGA_SEED_ITEM_BYTES
    mkdir "$PGA_SEED_FILE_DIR"
    lfs setstripe -c 32 "$PGA_SEED_FILE_DIR"
    lfs getstripe -d "$PGA_SEED_FILE_DIR" >stripe.txt
    ;;
  *) exit 2;;
esac
# Quota and free-space checks include 1 TiB for alignment output and sort.
showquota -N "$SCRATCH" >quota.txt
df -B1 "$SCRATCH" >filesystem.txt
"$python" - "${1:-spgemm}" <<'PY'
import re, shutil, sys, json
from pathlib import Path
q=next(x for x in Path("quota.txt").read_text().splitlines() if x.startswith("|") and x.split("|")[1].strip()=="pscratch")
def size(field):
    m=re.fullmatch(r"([0-9.]+)([KMGTPE]iB)",field.strip())
    return float(m[1]) * 1024**("KMGTPE".index(m[2][0])+1)
cols=q.split("|")
reserve=1<<40
if sys.argv[1]=="file":
    reserve+=json.loads(Path("gate.json").read_text())["census"]["producer_bytes"]+128*65536
if min(size(cols[3])-size(cols[2]),shutil.disk_usage(".").free)<reserve:
    raise SystemExit("scratch reserve exceeds available space")
PY
sha256sum "$binary" >binary.sha256
cp "$(dirname "$binary")/build.txt" .
git -C "$repo" rev-parse HEAD >script-revision
env | grep -E '^(PGA_|MPICH_|OMP_|SLURM_(JOB_ID|JOB_NODELIST|NTASKS|CPUS_PER_TASK|TASKS_PER_NODE))' | sort >configuration
launch=(srun --kill-on-bad-exit=1 --distribution=block:block --cpu-bind=cores)
"${launch[@]}" bash -c 'command -v ALNtoPAF >/dev/null && echo "$SLURM_PROCID $(hostname) $(taskset -pc $$)"' >placement
/usr/bin/time -o seconds -f %e "${launch[@]}" "$python" "$scripts/run_guard.py" "$binary" "$input" >out 2>merge.err
"$python" "$scripts/compare_census.py" "$count/merge.err" merge.err >counts-match
pafs=(out.rank*.paf)
[[ ${#pafs[@]} == "$SLURM_NTASKS" ]]
sort -S 4G --parallel=4 -T "$TMPDIR" "${pafs[@]}" >sorted.paf
sha256sum sorted.paf >paf.sha256
wc -l <sorted.paf >paf.lines
if [[ -n ${PGA_F100_COMPARE:-} ]]; then
 cmp sorted.paf "$PGA_F100_COMPARE"; touch paf-match
fi
touch PASS
