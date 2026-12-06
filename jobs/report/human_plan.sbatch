#!/bin/bash
#SBATCH -A m4341
#SBATCH -C cpu
#SBATCH -q regular
#SBATCH -N16
#SBATCH --ntasks-per-node=8
#SBATCH -c32
#SBATCH --exclusive
#SBATCH -t 00:25:00
#SBATCH -J pga-final-plan
#SBATCH -o %x.%j.log
set -eo pipefail
source "${PGA_EVAL:?}/jobs/report/human_common.sh"
census=${PGA_CENSUS_LOG:-$root/census/merge.err}
if [[ -z ${PGA_CENSUS_LOG:-} ]]; then (
    mkdir census
    cd census
    sha256sum "$PGA_CENSUS_BIN" >binary.sha256
    printf '%s\n' "$PGA_CENSUS_BIN" >binary
    export PGA_COUNT_ONLY=1
    unset PGA_SEED_EPOCH_BYTES
    "${launch[@]}" "$python" "$guard" "$PGA_CENSUS_BIN" "$fixture" >out 2>merge.err
); fi
PGA_EPOCH_PLAN_ONLY=1 "${launch[@]}" --export=ALL,PGA_EPOCH_PLAN_ONLY=1 "$python" "$guard" "$binary" "$fixture" >out 2>merge.err
"$python" "$report/human_gate.py" "$root" "$census" "$PGA_FREQ" "$nodes" "$PGA_SEED_EPOCH_BYTES" "$ceiling" >admission.json
cat admission.json
touch PLAN-PASS
