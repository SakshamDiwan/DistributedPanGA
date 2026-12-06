#!/bin/bash
#SBATCH -A m4341
#SBATCH -C cpu
#SBATCH -q regular
#SBATCH -N16
#SBATCH --ntasks-per-node=8
#SBATCH -c32
#SBATCH --exclusive
#SBATCH -t 03:00:00
#SBATCH -J pga-final-trial
#SBATCH -o %x.%j.log
set -eo pipefail
source "${PGA_EVAL:?}/jobs/report/human_common.sh"
plan=${PGA_PLAN:?passed preflight}
[[ -f $plan/PLAN-PASS ]]
cmp "$plan/build.txt" build.txt
cmp "$plan/input-tools.sha256" input-tools.sha256
census=$("$python" -c 'import json,sys; print(json.load(open(sys.argv[1]))["census"])' "$plan/admission.json")
"$python" "$report/human_gate.py" "$plan" "$census" "$PGA_FREQ" "$nodes" "$PGA_SEED_EPOCH_BYTES" "$ceiling" >admission.json
export PGA_SEED_ITEM_BYTES=$("$python" -c 'import json; print(json.load(open("admission.json"))["worker_bytes"])')
echo "PGA_SEED_ITEM_BYTES=$PGA_SEED_ITEM_BYTES" >>configuration
if [[ $PGA_FREQ == 100 || -n ${PGA_REFERENCE:-} ]]; then
    [[ -s ${PGA_REFERENCE:?complete sorted reference required} ]]
fi
if [[ -n ${PGA_PILOT:-} ]]; then
    "$python" "$report/human_repeat_gate.py" "$PGA_PILOT" "$PGA_REFERENCE" "$ceiling" >pilot-check.json
fi
/usr/bin/time -f %e -o seconds "${launch[@]}" "$python" "$guard" "$binary" "$fixture" >out 2>merge.err
"$python" "$report/human_gate.py" "$plan" "$census" "$PGA_FREQ" "$nodes" "$PGA_SEED_EPOCH_BYTES" "$ceiling" --run "$root" >counts-match
pafs=(out.rank*.paf); [[ ${#pafs[@]} == "$ranks" ]]
sort -S 4G --parallel=4 -T "$TMPDIR" "${pafs[@]}" >sorted.paf
[[ -s sorted.paf ]]
wc -l <sorted.paf >paf.lines
sha256sum sorted.paf >paf.sha256
if [[ -n ${PGA_REFERENCE:-} ]]; then
    printf '%s\n' "$PGA_REFERENCE" >reference.path
    cmp sorted.paf "$PGA_REFERENCE"
    touch paf-match PASS
else
    touch CANDIDATE
fi
