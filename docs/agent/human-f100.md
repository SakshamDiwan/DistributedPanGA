# Human chr6, 90 haplotypes, f=100

**Sixteen nodes ran the complete human f=100 alignment using bounded producer epochs.** The 1 GiB-per-rank configuration peaked at 114.82 GiB/node. Keeping every producer seed live would require 655.04–688.77 GiB/node for those buffers alone at the same 128 ranks. The regular partition's allocation ceiling was 476.37 GiB/node.

| Completed configuration | Slurm job | Pipeline wall | Sampled peak GiB/node |
|---|---:|---:|---:|
| 32 nodes, materialized SpGEMM | 62692860 | 2,830.60 s | 424.00 |
| 32 nodes, materialized native FastGA | 62692861 | 3,307.36 s | 425.34 |
| 16 nodes, bounded SpGEMM | 62694424 | 5,113.89 s | 114.82 |

The three configurations produced identical sorted PAF bytes, 21,625,819 rows. Comparison job 62694430 checked the bounded result. Each configuration ran once. The human f=100 independent standalone reference remains unavailable.

**Shared-file control.** Slurm recorded 62692862 as cancelled by the account after 11:00:29. Logs reached planning and contain zero completed seed-fill records, worker summaries or PAF comparisons. No cause inside file reservation, mapped fill or writeback can be isolated from these logs. The 53.79 GiB maximum reported at a completed stage is a partial observation. Collector 62692916 was also cancelled. The terminal summary was regenerated directly with `summarize_full.py` and is in `$SCRATCH/pga-f100-terminal-62692860.kGuTFF/results.jsonl`. No cancelled configuration was resubmitted.

## Measurements

The two count-only jobs used the same binary built from cd63ece. The yeast gate (62637825, 8 ranks, 17 s) matched full job 62617331 on every producer count, all 28,322 tasks, 37 giants, 5,074 blocks, 4,646 queue items, 10,493,640 largest-item bytes and 3,495,097,341 fetched bytes. The census independently sums the enumerated band bins back to every global task count and aborts on a discrepancy. Its factor traversal also passed the native sanitizer oracle on 682 cases.

Human job **62637838** ran on 16 CPU nodes, eight block-placed ranks per node, for **5 min 20 s**. Input is the indexed assembly in the [fixture manifest](../../jobs/human/MANIFEST.hsapiens90-chr6.txt). Count-only mode never allocated the producer windows. Its maximum sampled whole-node usage was **77.82 GiB**, including the OS. Maximum sparse factor construction and count times were 0.302 s and 46.471 s per rank.

| Exact scheduler quantity | Value |
|---|---:|
| Directed seeds, including multiplicities | 893,784,806,949 |
| Producer bytes, 13 bytes per seed | 11,619,202,490,337 |
| Active directed tasks / occupied task-band pairs | 1,700,819 / 265,263,748 |
| Largest task / largest band, seeds | 80,627,982 / 16,846,468 |
| Giants / blocks / queue items | 4,448 / 698,790 / 79,396 |
| Largest halo-expanded item, bytes | 1,048,049,704 |
| Largest one-strand sort allocation, bytes | 967,430,508 |
| Logical bytes fetched, including halos | 12,649,734,946,797 |
| Shared forward + reverse genome, bytes per node | 31,012,769,012 |

## Full-run placement model

Both placements use the same 128 ordered producers, prefix ownership and global queue. The 16-node producer distribution was measured from logged host names. The 32-node distribution regroups the same ranks in contiguous groups of four. At each rank, producer bytes ranged from 75.37 to 89.38 GiB (median 84.72 GiB).

| Node quantity, GiB | 16 × 8 ranks | 32 × 4 ranks |
|---|---:|---:|
| Producer min / median / max | 655.04 / 677.38 / 688.77 | 318.30 / 337.62 / 349.27 |
| Projected maximum at fill | 746.58 | 395.18 |
| Projected maximum at band planning | 782.06 | 427.28 |
| Projected maximum at alignment / cleanup | 808.25 | 448.46 |
| File-backed worker phase after unmap, excluding residual file cache | 119.48 | 99.18 |

The model sums actual producer bytes on each node. Fill adds measured pre-fill rank RSS. Planning includes the live genome, task arrays, local band allocation growth, owner copies, giant temporaries and up to two 1-GiB collective buffers per rank. Partial histogram flushes can overestimate native band-record counts. The worker estimate allows every rank to retain the largest item, two strand buffers and the largest sort array, 3.83 GiB per worker. Across phases the model includes the highest measured startup node usage (34.0 GiB) and a further 1 GiB per rank for runtime/MPI. It allows 16 GiB per node for chaining, raw group results and cleanup. Cleanup depends on alignments and that allowance is an estimate. The 32-node peak leaves 27.91 GiB below the partition limit. The guard also maintains a runtime floor of 32 GiB of physical MemAvailable. Node samples and Slurm's allocatable memory use different denominators.

The file-backed prototype still maps, fills and reorders the complete 10.57 TiB of seeds before unmapping; workers then read 11.50 TiB of logical ranges. The low worker-phase projection cannot establish a safe 16-node fill or planning peak. The next memory optimization should bound the producer working set during fill and planning, with direct writes partitioned by task and giant block. Measured maximum item size is under 1 GiB; changing the halo or splitting single bands has lower priority.

## Reproduce

From the feasibility checkout, build with the Perlmutter CPU environment and stage the Slurm scripts. The full-job binary should come from a clean PR #22 checkout. The full run uses 128 ranks, an isolated scratch directory, a fresh placement gate and a quota check. Every run records its binary hash, build and environment. The prior human reference in the fixture is f=10. No independent human f=100 reference has been certified.

```bash
bash jobs/spgemm/stage-build.sh
export PGA_COUNT_BIN="$SCRATCH/pga-spgemm-build-$(git rev-parse HEAD)/pga-mpi-merge"
export PGA_REPO="$PWD"
cp jobs/human/{07_count,08_full}.sbatch "$HOME/pga-jobs/human/"
cd "$HOME/pga-jobs/human"
y=$(sbatch --parsable -q debug -N1 -n8 --ntasks-per-node=8 -c32 -t 00:15:00 07_count.sbatch yeast)
export PGA_COUNT_GATE="$SCRATCH/pga-spgemm-$y/validation"
h=$(sbatch --parsable --dependency=afterok:$y --kill-on-invalid-dep=yes 07_count.sbatch human)
# After completion, regenerate all rank/node rows in bytes.
export PGA_CENSUS_DIR="$SCRATCH/pga-spgemm-$h"
for n in 16 32; do
  /usr/bin/python3.11 "$PGA_REPO/jobs/human/placement.py" "$PGA_CENSUS_DIR/merge.err" "$n" --tables "$PGA_CENSUS_DIR/placement"
done
export PGA_FULL_BIN="$SCRATCH/pga-spgemm-build-c685142e7a9722c8aadb889b09204e45d0107e7c/pga-mpi-merge"
sbatch 08_full.sbatch spgemm
```

The original run directories are `$SCRATCH/pga-spgemm-{62637825,62637838}`. The human directory includes per-rank and per-node tables in `placement/`. The producer and band records in `merge.err` suffice to regenerate them. At full-job submission, CPU allocation m4341 had 1,949 node-hours remaining. User scratch had 447.22 GiB used against 20 TiB and the filesystem reported 14 PiB available. Job 62653445 requested 32 CPU nodes for at most 12 hours.

The matched native MPI run (62661833) depends on successful completion of 62653445; the 32-node file-backed pilot (62661834, streaming revision 08f01b0) depends on the native run. Each uses the same rank order, counts, byte and quota gates and must match the SpGEMM sorted PAF byte for byte. The file pilot reserves 32 Lustre stripes for the 10.57 TiB backing file; its scratch admission includes a further 1 TiB for alignments and sorting. At submission the least free OST space exceeded 27 TiB. The independent standalone reference uses a single-node sort array sized by its most populated strand/panel. Its f=100 maximum panel size is unknown. Historical fixed job 61344226 ran at f=10 and cannot validate these PAFs.

At the December 5 recovery check, all three full jobs had zero elapsed time. SpGEMM was pending for resources with no scheduled start. Native and file retrieval were pending on dependencies. No full human runtime, peak memory, PAF or equality result was available. The closest completed primates14 RMA run spent about 414 s in alignment for 4.53 billion seeds at 32 ranks. Linear seed/rank extrapolation gives about 5.7 hours for the human alignment phase alone, before access skew, cleanup, sorting and PAF conversion. File writeback and reads add further uncertainty. Retain the 12-hour requests.

Summary job **62691326** runs after all three human allocations reach terminal states, including failures. It writes `$SCRATCH/pga-spgemm-62691326/results.jsonl` with allocation states, per-stage maximum rank times, measured RSS/node peak, projection error for passed runs, seed/fetch totals, PAF row counts, digests and comparison status. The same summary can be regenerated with `/usr/bin/python3.11 jobs/human/summarize_full.py 62653445 62661833 62661834`.

**Retry after compute-node preflight.** Job 62653445 passed the placement model but exited in six seconds before MPI. An unqualified `showquota` included home and attempted to invoke the unavailable GPFS tool `mmlsquota`. Its dependent native and file jobs cancelled without running. Changing the query to `showquota -N "$SCRATCH"` keeps the live Lustre quota check. Compute job **62692858** confirmed 447.35 GiB used / 20 TiB and a working Python launch. Corrected 32-node jobs are **62692860** (SpGEMM), **62692861** (native FastGA), **62692862** (file-backed). Collector **62692916** writes their terminal outcomes to `$SCRATCH/pga-spgemm-62692916/results.jsonl`.

**Bounded streaming preflight.** Job 62691595 (eight nodes, 128 ranks) planned 102 epochs and matched every producer count at f=100. Its largest planned producer window was 1,036,894,677 bytes, with at most two fill visits per anchor. Planning peaked at 129.89 GiB on that eight-node placement. For a 16-node regrouping the per-rank maxima bound simultaneous producer payloads at 7.30 GiB/node, compared with 688.77 GiB/node for full materialization. The estimated full bounded peak of 179.96 GiB/node includes workers, genome and cleanup assumptions. This planning run did not align the dataset. The full result appears below. [Bounded design, measured fixtures and models](https://github.com/SakshamDiwan/DistributedPanGA/blob/research/streamed-seed-groups/docs/agent/streamed-seed-groups.md)

**Completed 32-node baseline.** SpGEMM job 62692860 passed every producer count and all aggregate queue, block, halo and largest-item checks. Pipeline wall was 2,830.60 s; the allocation elapsed was 47:58. Sampled peak node usage was 424.00 GiB (24.45 GiB below projection); maximum rank RSS was 112.62 GiB. Maximum factor/count/fill kernel times were 0.288/44.866/266.806 s. Output had 21,625,819 sorted PAF rows, SHA-256 `9b6cbe20302c2cd293c113c31b5cde2e012029d91ae8ffab112778c4b9c2a5f7`. This is an implementation baseline. The standalone fixed human reference is f=10. Bounded preflight 62693841 passed on 16 nodes, peaking at 69.62 GiB in planning-only execution. Admission 62694423 accepted full bounded job 62694424; comparison 62694430 checks its PAF against 62692860.


### Completed human chr6 f=100 alignment

Bounded job **62694424** (ecc6efd, 16 CPU nodes × 8 ranks) completed all 102 epochs. The 128 per-rank sequences of actual epoch byte counts matched preflight 62693841. The queue processed 893,784,806,949 directed seeds across 1,700,819 tasks and 79,396 items, with 12,649,734,946,797 halo-inclusive fetch bytes. Its largest item was 1,048,049,704 bytes. The full-run planning index required at most two fill visits per anchor. The producer windows peaked at 7.297 GiB on one node, exactly as planned.

| Human f=100, same 128 ranks | 32-node SpGEMM RMA 62692860 | 16-node bounded SpGEMM 62694424 |
|---|---:|---:|
| Pipeline wall, s | 2,830.60 | 5,113.89 |
| Slurm elapsed | 47:58 | 1:26:05 |
| Sampled node peak, GiB | 424.00 | 114.82 |
| Highest process RSS, GiB | 112.620 | 23.327 |
| Largest producer allocation, MiB | 91,522.15 | 988.86 |
| Full-run model, GiB/node | 448.46 | 179.96 |
| Pipeline wall × nodes, node-hours | 25.16 | 22.73 |
| Global epoch planning / seed count, s | 0 / 44.87 | 236.44 / 46.52 |
| Factor build / fill kernel only, s | 0.29 / 266.81 | 0.30 / 167.69 |
| Fill with window setup / cost / split, s | 366.47 / 273.84 / 53.67 | 357.25 / 320.89 / 57.09 |
| Queue coordination and wait / fetch, s | 75.18 / 5.92 | 279.39 / 28.86 |
| Seed sort / alignment including sort, s | 479.73 / 1,967.65 | 479.90 / 2,615.23 |
| Giant cleanup / final sort and merge / conversion, s | 29.33 / 4.53 / 1.29 | 2,001.55 / 4.99 / 1.60 |

The 16-node peak was 65.14 GiB below its projection. It occurred during alignment and cleanup. The distributed-sort interval peaked at 72.48 GiB. Summing distinct host high-water marks gives 1,802.64 GiB over 16 hosts versus 13,171.86 GiB over 32 hosts. These are upper bounds on the peak of simultaneous sampled usage; no synchronized cluster-wide RSS was measured. The per-node peak fell 72.9% with 80.7% longer wall time. Node placement and storage changed together, so this comparison does not isolate the causal effect of streaming. Timers overlap and report maximum per-rank sums across epochs, except for rank-zero global epoch planning. Within the bounded run, the mean rank cleanup wall was 1,833.76 s and the arrival-skew proxy was 1,827.78 s.

Comparison job **62694430** verified the full sorted PAFs byte for byte (3,109,670,955 bytes, **21,625,819 rows**, SHA-256 `9b6cbe20302c2cd293c113c31b5cde2e012029d91ae8ffab112778c4b9c2a5f7`). Both full runs have their PASS marker and the comparator has `paf-match`. This establishes bounded versus materialized SpGEMM equality at f=100. The archived independent human FastGA reference is f=10. At collection time native RMA 62692861 and file-backed 62692862 were pending, with collector 62692916.


### Human native-kernel control

Job **62692861** completed in 55:59 on 32 nodes × 4 ranks. It used the same c685142 binary, rank count and placement policy as 62692860 in a separate allocation, with `PGA_SEED_KERNEL=fastga`. It matched every producer count and all census queue metrics. Both jobs materialized 11,619,202,490,337 seed bytes. Its `paf-match` gate compared all 21,625,819 sorted rows with 62692860. The bounded output matched the same file in 62694430.

| Human f=100 on 32 nodes | Native FastGA RMA 62692861 | SpGEMM RMA 62692860 |
|---|---:|---:|
| Pipeline wall, s | 3,307.36 | 2,830.60 |
| Sampled peak per node, GiB | 425.34 | 424.00 |
| Maximum rank RSS, GiB | 112.842 | 112.620 |
| Count / fill kernel, s | 159.25 / 638.37 | 44.87 / 266.81 |
| Maximum same-rank factor + count + fill, s | 790.22 | 310.15 |
| Fill with window setup / cost / split, s | 737.51 / 274.57 / 51.93 | 366.47 / 273.84 / 53.67 |
| Alignment including seed sort / cleanup, s | 1,964.04 / 29.38 | 1,967.65 / 29.33 |

SpGEMM cut pipeline wall by 14.4% with nearly the same memory peak. Its combined seed-kernel time was 60.8% lower. The native-kernel peak was 23.12 GiB below its 448.46 GiB/node projection. These comparisons use one allocation per mode. All three human PAFs agree across the two DistributedPanGA kernels and the two storage/placement configurations. An independent standalone FastGA f=100 reference remains unavailable. The terminal file-backed outcome is recorded above.

**4 GiB producer preflight.** Planning-only 62716729 passed on 16 nodes × 8 ranks. All 128 producers matched the census, with 26 epochs, at most two fill visits per anchor, and 27.861 GiB/node of planned concurrent seed payload. Measured planning peak was 89.931 GiB/node, with a maximum increase of 44.823 GiB over host startup. The full-run estimate is 203.96 GiB/node. The only measured 16-node alignment uses the 1 GiB budget. [Detailed results](https://github.com/SakshamDiwan/DistributedPanGA/blob/research/streamed-seed-groups/docs/agent/streamed-seed-groups.md)
