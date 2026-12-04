# Sourced from a batch script with errexit, nounset and pipefail enabled.
module load cpu
module unload darshan
export PATH="$HOME/FASTGA:$PATH" MPICH_GPU_SUPPORT_ENABLED=0 MPICH_ASYNC_PROGRESS=1
export OMP_NUM_THREADS=1 PGA_SHARED_RC=1 PGA_ALNTOPAF_TIMEOUT=600 LC_ALL=C
unset PGA_PAIR_TASKS PGA_EXCHANGE_ROUND_BYTES
export PGA_MEM_STAGE_RESET=1
repo=${PGA_REPO:-$HOME/pga-build/spgemm}
build=${PGA_BUILD:?export the immutable build directory}
fixed=${PGA_FIXED_FASTGA:-$HOME/pga-build/fastga-fix/FastGA}
root="$SCRATCH/pga-spgemm-$SLURM_JOB_ID"
fixture="$SCRATCH/pga-fixtures"
mkdir "$root"
cd "$root"
mkdir tmp
export TMPDIR="$root/tmp"
cp "$build/build.txt" .
sha256sum -c "$build/binary.sha256"
{
    date -u
    scontrol show job "$SLURM_JOB_ID"
    module list
    env | grep -E '^(PGA_|MPICH_|OMP_|SLURM_(JOB_ID|JOB_NODELIST|CPUS_PER_TASK|NTASKS|TASKS_PER_NODE)|LC_ALL|CRAYPE_|PE_ENV|PATH=)' | sort
    sha256sum "$fixed" "$(command -v ALNtoPAF)"
    git -C "$(dirname "$fixed")" rev-parse HEAD
    git -C "$(dirname "$fixed")" diff -- FastGA.c
} > provenance.txt 2>&1
srun --cpu-bind=cores bash -c 'echo "$SLURM_PROCID $(hostname) $(taskset -pc $$) $(command -v ALNtoPAF)"; command -v ALNtoPAF >/dev/null' > placement.txt

benchmark() {
    local name=$1 stem=$2 f=$3 ranks=$4 gold=${5:-} n=$SLURM_JOB_NUM_NODES
    local dir="$root/$name-f$f-r$ranks" k
    # A timed-out allocation may already have certified whole pairs. Reuse only
    # the same build's PASS marker; a half-finished pair needs matched nodes.
    if [[ -n ${PGA_RESUME_ROOT:-} ]]; then
        cmp "$root/build.txt" "$PGA_RESUME_ROOT/build.txt"
        if [[ -f "$PGA_RESUME_ROOT/${dir##*/}/PASS" ]]; then
            echo "Reusing $PGA_RESUME_ROOT/${dir##*/}/PASS"
            return 0
        fi
        if [[ -z "$gold" && -s "$PGA_RESUME_ROOT/${dir##*/}/reference.path" ]]; then
            gold=$(cat "$PGA_RESUME_ROOT/${dir##*/}/reference.path")
        fi
    fi
    mkdir "$dir"
    if [[ -z $gold ]]; then
        gold="$root/$name-f$f.reference.paf"
        if [[ ! -s $gold ]]; then
            (
                cd "$(dirname "$stem")"
                # Single-node reference work files only. The index, 1aln, PAF
                # and all timed MPI outputs always reside on shared storage.
                ref_tmp=$(mktemp -d "${PGA_REF_TMPDIR:-$TMPDIR}/pga-ref-$SLURM_JOB_ID-XXXXXX")
                "$fixed" -T8 "-f$f" "-1:$dir/reference" "-P$ref_tmp" "$(basename "$stem")"
                rmdir "$ref_tmp"
            ) >"$dir/reference.log" 2>&1
            ALNtoPAF -T8 "$dir/reference.1aln" | sort -S 2G -T "$TMPDIR" > "$gold"
        fi
    fi
    test -s "$gold"
    printf '%s\n' "$gold" > "$dir/reference.path"
    for k in fastga spgemm; do
        (
            mkdir "$dir/$k"
            cd "$dir/$k"
            mkdir scratch
            export PGA_SCRATCH_DIR="$PWD/scratch" PGA_SEED_KERNEL=$k PGA_FREQ=$f
            /usr/bin/time -o seconds -f %e srun --kill-on-bad-exit=1 --cpu-bind=cores \
                -N "$n" -n "$ranks" --ntasks-per-node="$((ranks/n))" -c "$SLURM_CPUS_PER_TASK" \
                "$build/pga-mpi-merge" "$stem" >stdout 2>merge.err
            p=(out.rank*.paf)
            [[ ${#p[@]} == "$ranks" ]]
            sort -S 2G -T "$TMPDIR" "${p[@]}" > sorted.paf
            cmp sorted.paf "$gold"
            sha256sum sorted.paf > paf.sha256
        )
    done
    cmp "$dir/fastga/sorted.paf" "$dir/spgemm/sorted.paf"
    # Require identical producer counts per rank and the same global task count.
    for k in fastga spgemm; do
        sed -nE 's/^\[seed-fill\] rank=([0-9]+) fill_s=[^ ]+ tasks=([0-9]+) seeds=([0-9]+)$/\1 \2 \3/p' \
            "$dir/$k/merge.err" | sort -n > "$dir/$k/counts"
        [[ $(wc -l < "$dir/$k/counts") == "$ranks" ]]
    done
    cmp "$dir/fastga/counts" "$dir/spgemm/counts"
    touch "$dir/PASS"
    echo "PASS $name f=$f ranks=$ranks $(wc -l < "$gold") PAF rows"
}
