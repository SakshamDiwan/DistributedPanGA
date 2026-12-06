#!/bin/bash
#SBATCH -A m4341
#SBATCH -C cpu
#SBATCH -q regular
#SBATCH -N16
#SBATCH --ntasks-per-node=8
#SBATCH -c32
#SBATCH --exclusive
#SBATCH -t 01:30:00
#SBATCH -J pga-final-rma
#SBATCH -o %x.%j.log
set -eo pipefail
source "${PGA_EVAL:?}/jobs/report/human_common.sh"
unset PGA_SEED_EPOCH_BYTES
census=${PGA_CENSUS_LOG:?same-cutoff, same-rank count-only output}
controls=${PGA_CENSUS_TOOLS:?immutable census helpers}
reference=${PGA_REFERENCE:?complete cross-rank reference PAF}
[[ $PGA_FREQ == 50 && $nodes == 16 && -s $reference ]]
"$python" "$controls/placement.py" "$census" "$nodes" --gate-mib "$ceiling" >admission.json
for kernel in fastga spgemm; do (
    mkdir "$kernel"; cd "$kernel"
    mkdir scratch tmp
    export PGA_SCRATCH_DIR=$PWD/scratch TMPDIR=$PWD/tmp PGA_SEED_KERNEL=$kernel
    env | grep -E '^(PGA_|MPICH_|OMP_|SLURM_(JOB_ID|JOB_NODELIST|NTASKS|CPUS_PER_TASK))' | sort >configuration
    /usr/bin/time -f %e -o seconds "${launch[@]}" "$python" "$guard" "$binary" "$fixture" >out 2>merge.err
    "$python" "$controls/compare_census.py" "$census" merge.err >counts-match
    pafs=(out.rank*.paf); [[ ${#pafs[@]} == "$ranks" ]]
    sort -S 4G --parallel=4 -T "$TMPDIR" "${pafs[@]}" >sorted.paf
    cmp sorted.paf "$reference"
    printf '%s\n' "$reference" >reference.path
    wc -l <sorted.paf >paf.lines
    sha256sum sorted.paf >paf.sha256
    touch PASS paf-match
); done
touch PASS
