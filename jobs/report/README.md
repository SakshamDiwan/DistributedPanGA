# Reproduce the final evaluation

Use the frozen human binary at ecc6efd, the count-only build at cd63ece,
the ablation binary at eaa144c and the trace binary at b89e511. Each
build has a compiler/module log and the runtime jobs archive a SHA-256.
The historical source reports and job scripts remain in their own branches.

On Perlmutter, run from the evaluation worktree:

```bash
rev=$(git rev-parse HEAD)
export PGA_EVAL="$SCRATCH/pga-eval-controls-$rev"
mkdir "$PGA_EVAL"
git archive "$rev" jobs/report jobs/spgemm | tar -x -C "$PGA_EVAL"
mkdir -p "$HOME/pga-jobs/report"
cp "$PGA_EVAL/jobs/report/"*.sbatch "$HOME/pga-jobs/report/"
export PGA_BUILD="$SCRATCH/pga-spgemm-build-$(git rev-parse ecc6efd)"
export PGA_CENSUS_BIN="$SCRATCH/pga-census-build-$(git rev-parse cd63ece)/pga-mpi-merge"
cd "$HOME/pga-jobs/report"
plan=$(sbatch --parsable -N32 human_plan.sbatch 100 4294967296)
export PGA_PLAN="$SCRATCH/pga-eval-$plan"
export PGA_REFERENCE="$SCRATCH/pga-spgemm-62692860/sorted.paf"
sbatch -N32 --dependency=afterok:"$plan" --kill-on-invalid-dep=yes human_trial.sbatch 100 4294967296
```

For another budget at 128 ranks and f100, set `PGA_CENSUS_LOG` to
`$SCRATCH/pga-spgemm-62637838/merge.err` to reuse the saved exact census.
Keep a unique output per trial, preserve prior plans and pass the same
budget to the full trial. Human f50 starts with a candidate reference.
It may enter the manifest as a certified trial only after a separate
rank count passes a byte-for-byte comparison.

For the matched ablation use `17_seed_providers.sbatch yeast7` from
this revision and the eaa144c binary, with the control scripts staged as
described in `jobs/spgemm/README.md`. For paired instrumentation use
`queue_profile.sbatch REP` with the b89e511 build. The latter records
queue-item traces and actual source/target placements. The local/remote byte
classification is by host, and ignores protocol headers, caching and NIC
retransmissions. The issue interval includes the call loop; the completion
interval covers its flush and timer bookkeeping. Synchronization metrics
are the original publication and teardown windows, and instrumented
cleanup collectives.

Rebuild the results and figure files from saved evidence:

```bash
export PYTHONDONTWRITEBYTECODE=1
/usr/bin/python3.11 jobs/report/inventory.py report/evaluation/trial_catalog.tsv report/evaluation/trials.tsv
module load python
python report/evaluation/make_figures.py
```

Figures require three independent certified observations per arm.
The curves require at least two comparable node counts. Profile
figures use a median wall-time trace for each cutoff. Interval marks
are the observed minimum and maximum around medians; translucent
points are raw trials. The plotting code has no experimental values
embedded in it.
