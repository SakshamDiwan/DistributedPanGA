#!/bin/bash
#SBATCH --account=m4341
#SBATCH --constraint=cpu
#SBATCH --qos=debug
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=2
#SBATCH --cpus-per-task=128
#SBATCH --exclusive
#SBATCH --time=00:30:00
#SBATCH --job-name=pga-correctness
#SBATCH --output=%x.%j.log
set -eo pipefail
source "$HOME/pga-jobs/spgemm/bench.sh"
set -u
if [[ -n ${PGA_RESUME_ROOT:-} && -s "$PGA_RESUME_ROOT/input/small6.gix" ]]; then
    input="$PGA_RESUME_ROOT/input"
else
    input="$root/input"
    mkdir "$input"
    cd "$input"
    /usr/bin/python3.11 "$repo/tests/fixtures/small/gen_fixture.py" small6.fa
    FAtoGDB small6.fa
    GIXmake -T4 small6
fi
cd "$root"
benchmark small6 "$input/small6" 10 1
for f in 10 50 100; do benchmark small6 "$input/small6" "$f" 2; done
