# Perlmutter seed-kernel comparison

Build on a Perlmutter login node. The two kernels share one binary. `PGA_SEED_KERNEL` accepts `fastga` (default) or `spgemm`. `PGA_FREQ` sets the strict frequency cutoff. The production interface takes a GDB stem.

```bash
cd "$HOME/pga-build/spgemm"    # the feature checkout
export PGA_REPO=$PWD
/usr/bin/python3.11 -m unittest discover -s docs/agent/sparse_matrix -p 'test_*.py'
/usr/bin/python3.11 docs/agent/sparse_matrix/c_oracle.py
bash jobs/spgemm/stage-build.sh
export PGA_BUILD="$SCRATCH/pga-spgemm-build-$(git rev-parse HEAD)"
cd "$HOME/pga-jobs/spgemm"
J1=$(sbatch --parsable 01_correctness.sbatch)
J2=$(sbatch --parsable --qos=regular --time=01:00:00 --dependency=afterok:$J1 --kill-on-invalid-dep=yes 02_small_bench.sbatch)
J3=$(sbatch --parsable --dependency=afterok:$J2 --kill-on-invalid-dep=yes 03_primates_bench.sbatch)
PGA_PRIMATES=14 sbatch --nodes=2 --time=01:30:00 --dependency=afterok:$J3 --kill-on-invalid-dep=yes 03_primates_bench.sbatch
```

On an allocation timeout, set `PGA_RESUME_ROOT="$SCRATCH/pga-spgemm-<timed-out-jobid>"` for that job's retry, then reattach downstream dependencies to the successful retry. The helper checks the build manifest, reuses finished reference files, and skips only complete pairs bearing PASS markers. Include both roots when collecting metrics. A correctness mismatch requires diagnosis before the ladder can advance.

For a single missing yeast pair, submit `PGA_CASE=yeast50 sbatch 02_small_bench.sbatch`. Accepted cases are `yeast10`, `scer10`, `yeast50`, and `yeast100`. `PGA_REF_TMPDIR` can redirect only the patched single-node reference's temporary work files, e.g. to node-local /tmp when the dataset fits. Its reference 1aln and PAF and every measured MPI output always use shared scratch.

The build helper creates a new directory and prints its path. For a rerun of the same revision, reuse the directory after verifying its `binary.sha256`. Git SHA, build command, compiler, module list, relevant environment, node list, rank binding, tool hashes and reference patch are kept in shared scratch. Each step has the enclosing job's walltime limit. Every pair uses the same nodes, CPU binding, ranks, GDB and converter. Each timed run launches the native kernel first. One trial gives paired observations with potential warm-cache and queue scheduling effects.

Small6 uses the tracked six-contig generator. The scratch fixtures are yeast7, scerevisiae8, primates4-chr6 and primates14-chr6. `$HOME/FASTGA` provides FAtoGDB, GIXmake and ALNtoPAF. The separate self-alignment reference is `$HOME/pga-build/fastga-fix/FastGA`, upstream `178afcb` with all four endpoints cleared in the self-straddle branch. Use `PGA_FIXED_FASTGA` for another checkout of the same reference. Existing fixed, C-locale sorted PAFs are reused at f=10 for yeast7 and both primate fixtures. Other tested cutoffs use freshly generated references. Comparing sorted complete lines retains duplicate alignments.

Inspect `$HOME/pga-jobs/spgemm/%x.%j.log`, then the per-configuration `merge.err`, `counts`, and `paf.sha256` under `$SCRATCH/pga-spgemm-<jobid>/`. A PASS marker requires a successful exit, reference and between-kernel PAF equality, and agreement on each rank's seed total and the global task count.

```bash
sacct -j "$J1,$J2,$J3" -o JobID,State,Elapsed,NNodes,NTasks,MaxRSS
/usr/bin/python3.11 "$PGA_REPO/jobs/spgemm/metrics.py" "$SCRATCH/pga-spgemm-$J1" "$SCRATCH/pga-spgemm-$J2" "$SCRATCH/pga-spgemm-$J3"
```

The parser reports maximum rank-local times per phase, maximum same-rank sum for the kernel, requested factor capacity, maximum process VmHWM across stages, highest sampled node usage, and wall seconds around srun. Node usage includes the OS and other processes. It converts the driver's million-KiB units to GiB. FastGA has zero explicit factor bytes and uses its existing prefix cache. Sparse factor bytes exclude allocator bookkeeping and transient realloc copies. The adapter build is common to both kernels and separately timed in the existing `[pr1]` line.

### Monitor a job chain in one invocation

Run the monitor on a login node. It sleeps between batched queries and writes one TSV row per allocation, including state, Slurm exit code, elapsed time, batch log and scratch path. It uses squeue while jobs are active and sacct for accounting after they leave the queue. The default interval is 90 seconds. Exit status 0 means every job completed successfully, 1 identifies terminal failures, and 2 means the monitor reached its own timeout. A monitor timeout leaves jobs running.

```bash
cp "$PGA_REPO/jobs/spgemm/monitor.py" "$HOME/pga-jobs/spgemm/"
/usr/bin/python3.11 "$HOME/pga-jobs/spgemm/monitor.py" --interval 90 --timeout 86400 \
  --output "$SCRATCH/spgemm-jobs.tsv" 62617329 62617331 62617333 62617336
```

For the focused pre-review regression, build the binary, copy `06_review.sbatch` to the execution directory and submit it there with `sbatch 06_review.sbatch`. Set `PGA_REPO` to the built feature checkout. Optional `PGA_STREAM_REPO` adds file-backed and empty-output cases from a separately built research checkout. The script accepts `PGA_SMALL_STEM` and `PGA_SMALL_REF` for alternate paths to the small6 fixture and its fixed f=10 reference.

### Bounded producer experiment

On `research/streamed-seed-groups`, `PGA_SEED_KERNEL=spgemm PGA_SEED_EPOCH_BYTES=<bytes>` selects a per-rank seed window limit. `PGA_SEED_ITEM_BYTES` separately limits the raw worker item, including halos (default 256 MiB in epoch mode). An indivisible scheduler unit, excessive anchor replay or an oversize worker item fails explicitly. The fixed producer budget covers seed payloads; the adapter, anchor index, planning histograms and worker workspace are additional allocations.

```bash
bash jobs/spgemm/stage-build.sh
export PGA_BUILD="$SCRATCH/pga-spgemm-build-$(git rev-parse HEAD)"
cp jobs/spgemm/check_epochs.py "$HOME/pga-jobs/spgemm/"
cd "$HOME/pga-jobs/spgemm"
f=$(sbatch --parsable 07_bounded.sbatch fixtures)
p=$(sbatch --parsable -q regular -N1 --ntasks-per-node=16 -c16 -t 00:45:00 --dependency=afterok:$f --kill-on-invalid-dep=yes 07_bounded.sbatch primates4)
sbatch -q regular -N2 --ntasks-per-node=16 -c16 -t 01:00:00 --dependency=afterok:$p --kill-on-invalid-dep=yes 07_bounded.sbatch primates14
```

The fixture and primate gates require byte-identical sorted patched-reference PAFs, equal per-producer totals, task/giant/block/item counts, halo fetch volume and maximum item size, and compliance with the epoch payload budget. Each baseline uses the same dataset, cutoff and rank count. Job 62634079 provides two-node yeast RMA/file controls. The trials use separate allocations, so sampled whole-node memory includes varying OS usage.

For exact core/halo and producer offset/length comparisons, stage a build with `PGA_TRACE_QUEUE_RANGES` support (5f02471 or later) and submit `09_exact_ranges.sbatch` or `11_empty_producers.sbatch`. Diagnostics are opt-in and write one catalog per rank. The 16-node `08_epoch_plan.sbatch` uses 128 ranks and a 1 GiB producer budget. It checks every rank/epoch against the validated census, writes `epoch-bytes.rank*.tsv`, and never enters alignment. Use `plan_report.py PLAN_DIR` to read the measured memory intervals and the planned byte distribution.

The full human job requires a successful 16-node preflight using the same executable. Stage the helpers from the controls commit and submit from the execution directory:

```bash
export PGA_BUILD="$SCRATCH/pga-spgemm-build-$(git rev-parse ecc6efd)"
export PGA_PLAN_DIR="$SCRATCH/pga-spgemm-62693841"
export PGA_32_DIR="$SCRATCH/pga-spgemm-62692860"
controls=$(git rev-parse 5bf1ef7)
mkdir -p "$SCRATCH/pga-epoch-controls-$controls"
git archive "$controls" jobs/spgemm | tar -x -C "$SCRATCH/pga-epoch-controls-$controls"
export PGA_CONTROLS="$SCRATCH/pga-epoch-controls-$controls/jobs/spgemm"
cd "$HOME/pga-jobs/spgemm"
/usr/bin/python3.11 "$PGA_CONTROLS/check_human_epochs.py" "$PGA_PLAN_DIR" "$SCRATCH/pga-spgemm-62637838/merge.err" --ceiling-mib 487802
sbatch --dependency=afterok:62693841:62691241:62693983:62694227 --kill-on-invalid-dep=yes 10_human_bounded.sbatch
```

The batch job reads the live partition limit and scratch quota, checks the preflight again and enforces 32 GiB of physical memory reserve per node. The worker limit equals the measured maximum halo-expanded item. The 12-hour cap allows for the roughly 5.7-hour linear alignment estimate from primates14, epoch synchronization, cleanup, and conversion. Its maximum charge is 192 CPU node-hours. A passing count/queue check certifies scheduler demand. Exact human PAF comparison requires the corresponding completed f=100 output.

For the sanitized integrated MPI check, build a clean revision with `make -B CC=cc pga-mpi-merge-asan` in the CPU module environment. Copy `tests/bin/pga-mpi-merge-asan` and the build command/revision in `build.txt` to a new shared build directory, then run `sha256sum "$PGA_SAN_BUILD/pga-mpi-merge-asan" > "$PGA_SAN_BUILD/binary.sha256"`. Submit `13_sanitize.sbatch` from the staged execution directory with `PGA_SAN_BUILD` exported. The run validates the sorted fixed-reference PAF and checks the sanitizer log.

### Vendor and cleanup comparisons

`14_onelib_ab.sbatch` builds two standalone FastGA/ALNtoPAF pairs from a git archive of upstream 178afcb. Only one pair receives the guarded ONE file from the dedicated vendor commit. The job compares new small6 and yeast7 alignments, verifies both converters on archived unmodified primate alignments, then counts exact multiset differences against retained bounded outputs. All results and binary hashes stay in the job directory. It requires a local upstream clone and the vendor branch, which can be specified with `PGA_FASTGA_SOURCE` and `PGA_VENDOR_REPO`.

To reproduce job 62711683, stage the profiling build, copy `check_epochs.py` and submit `15_profile_primates14.sbatch` from the execution directory with `PGA_BUILD` exported. The allocation runs three profiled modes on the same two nodes and verifies every full PAF. Run `python3 jobs/spgemm/epoch_profile.py RUN_DIR ...` for queue skew estimates, per-collective and CPU timings when available, and stage memory. Use `epoch_metrics.py` for wall time, rank RSS, node peak and producer capacity.

To estimate producer payloads after combining groups of consecutive preflight epochs, run:

```bash
/usr/bin/python3.11 jobs/spgemm/plan_report.py "$SCRATCH/pga-spgemm-62693841" --group 1 2 4 8
```

This uses the tested placement and every recorded per-rank epoch size. It estimates producer capacity for joined boundaries, with alignment and cleanup memory outside the calculation. A larger budget can give the planner different boundaries.

For the 4 GiB candidate used in planning-only job 62716729, copy `08_epoch_plan.sbatch` to the execution directory and pass the per-producer budget in bytes:

```bash
export PGA_BUILD="$SCRATCH/pga-spgemm-build-$(git rev-parse ecc6efd)"
cp jobs/spgemm/08_epoch_plan.sbatch "$HOME/pga-jobs/spgemm/"
(cd "$HOME/pga-jobs/spgemm" && sbatch -t 00:15:00 08_epoch_plan.sbatch 4294967296)
```

The checks are the same as for the 1 GiB plan. The script verifies the full census and placement without allocating producer windows. Existing full-alignment admission still requires the validated 1 GiB configuration.
