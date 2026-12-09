#!/bin/bash
# Build a clean tracked revision once and reuse it for both kernels in every job.
set -eo pipefail
module load cpu
module unload darshan
set -u
repo=$(git rev-parse --show-toplevel)
cd "$repo"
git diff --quiet HEAD -- src lib Makefile
rev=$(git rev-parse HEAD)
build="$SCRATCH/pga-spgemm-build-$rev"
mkdir "$build"
make -B CC=cc pga-mpi-merge > "$build/build.txt" 2>&1
{ git rev-parse HEAD; cc --version; module list; } >> "$build/build.txt" 2>&1
cp pga-mpi-merge "$build/"
sha256sum "$build/pga-mpi-merge" > "$build/binary.sha256"
mkdir -p "$HOME/pga-jobs/spgemm"
cp jobs/spgemm/*.sh jobs/spgemm/*.sbatch "$HOME/pga-jobs/spgemm/"
echo "export PGA_BUILD=$build"
