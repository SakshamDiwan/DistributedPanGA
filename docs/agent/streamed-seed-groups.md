# Serving complete alignment windows from shared scratch

## Exact unit of work

A seed addresses a directed (orientation, anchor contig, partner contig) task. In `pga-mpi-merge.c`, `compute_window_costs` combines producer histograms and caps each band's contribution at 30 for scheduling. `split_giants` uses true local counts to partition each giant into a stable sequence of blocks. `build_queue` assigns a group the windows whose **first** band lies in its closed core range. Its byte range on every producer includes the preceding and following block where present. Ordinary batches contain whole tasks.

The neighbor blocks matter. In `fastga_pipeline.c:align_contigs`, the current band and its successor are traversed together, merging anti-diagonal positions. The preceding context influences the `new || aux` decision. Cutting individual bands into independent alignments can change chains at a boundary. Workers concatenate fragments from **all** producers, run the existing per-strand reimport and full-record sort, and restrict giant output by the core range. `cleanup_giants` routes raw results to giant % ranks, orders them by group and executes FastGA step 6 once over the entire giant. Preserve that operation, including empty groups and duplicates.

## Memory and work

Let B be the producer's native seed bytes, A the occurrence adapter, F the prefix factors, W the largest halo-expanded item handled by a worker, s the wire width and h the sort width. Original fill requires A + F + B plus task counts. Planning overlaps B with band metadata and a temporary as large as the producer's largest giant task. During alignment the main seed buffers occupy roughly B + 3W + h × (largest one-strand seed count). Capacities persist across items. Shared genome pages, raw alignments, collective cleanup buffers and MPI allocations add separate terms. Node peaks require concurrent-rank measurements.

| Supply method | Producer lifetime | Work and traffic |
|---|---|---|
| Current RMA | B resident through global cleanup and final alignment-file merge | One generation count/fill pair. RMA reads include replicated halos. |
| Shared-file experiment | Back task-ordered fill with a shared file, keep its mapping through block partitioning, flush and unmap before item claims | Existing pass order and counts. Disjoint producer ranges share one file. Each worker reads exactly the published ranges with positional reads. Writeback, page cache and small random reads may dominate. |
| Regenerate from factors | Retain A + F and an index of candidate anchors/prefixes. Drop B entirely. | A planning traversal must derive uncapped counts and band/block demand. Unindexed per-item replay visits every rank's candidates for every item. A viable design groups requests by task range and epoch, batches rank-to-rank responses, and applies the same band transform/halo filter. Dynamic independent workers cannot invoke an unmatched collective; use a progress service or synchronized epochs with backpressure. |

The file experiment isolates worker-phase residency. Its mapped fill can still touch all B bytes. Unmapping releases process mappings; the filesystem may retain reclaimable pages. The worker reuses one item buffer and the existing strand/sort capacities. A byte ceiling on the raw item guards intake only. Before promising a hard process limit, budget strand/sort space, band planning and cleanup independently.

On measured primates14 f=10, B totaled 49.86 GB across two nodes and reached 1.60 GB on one rank. W reached 0.91 GB. A file service would see 115.36 GB of logical reads (2.31× output volume) plus initial writes and block reordering. On yeast7 f=100 the analogous values are 3.49 GB output, 0.44 GB maximum producer, 10.49 MB maximum item and 3.50 GB fetched. These are logical volumes from PR #22, not device bandwidth measurements.

**Oversize groups.** First split batches at task boundaries, then split giant core ranges with complete halos and recalculate exact byte sizes. A single dense band plus its neighbor may exceed the budget even at minimum granularity. A correct first experiment reports the offending item and exits before allocating it. A later fallback needs externally sorted band runs and a stateful two-band traversal that preserves ordering, anti-diagonal ties, coverage, chain breaks and whole-giant cleanup. Arbitrary record pages cannot be aligned independently.

**Decision criterion.** Compare fixed-reference PAFs, native seed counts, maximum worker item, worker-phase and global rank/node peaks, writeback time and fetch time. If planning remains the peak, replace the mapped fill with bounded, coalesced task/block writes after a histogram pass. Consider indexed regeneration only when measured I/O is large enough to justify retaining the adapter and repeatedly evaluating eligible partners.

## Preliminary experiment on Perlmutter

Job **62634079** completed in 1 min 20 s (exit 0:0), executable revision `b669a81`. Both yeast7 runs used the sparse kernel, f=100, the same two CPU nodes, four ranks per node and 64 logical CPUs per rank. RMA ran first; file retrieval ran second with a 16 MiB raw item limit. The largest item was 10,493,640 bytes. Both modes produced **387,984,509 directed seeds in 28,322 tasks** and matched all **332,904** sorted PAF rows from patched FastGA (SHA-256 prefix `48b606113c11b03f`). Both fetched 3,495,097,341 logical bytes for 3,491,860,581 producer bytes. A two-node small6 file run matched all 24 independent PAF rows. A separate small6 step with a one-byte limit rejected a 1,281-byte giant-group item before worker allocation, as expected.

| Measured quantity, yeast7 | RMA | Shared file |
|---|---:|---:|
| Maximum process RSS, GiB | 0.886 | 0.827 |
| Highest sampled node usage over run, GiB | 33.95 | 32.42 |
| Highest node sample in alignment interval, GiB | 33.19 | 31.09 |
| Maximum rank time publishing seed storage, s | <0.001 | 0.320 |
| Maximum rank time fetching seed payloads, s | 0.101 | 2.772 |
| End-to-end wall time including srun, s | 19.14 | 44.67 |

File mode released 390.0–419.5 MiB of RSS per rank across flush/unmap. The sampled global node peak fell by **1.53 GiB (4.5%)**, and the alignment interval peak fell by 2.10 GiB. Wall time grew by **25.53 s (2.33×)**. Fetch time covers positional reads; mapped stores, writeback during fill/partition, reservation, synchronization, and filesystem contention also affect wall time. The experiment measured logical read volume; physical device I/O and cache hit rates are unknown. The default worker buffers retain high-water capacities until their existing cleanup points. A successful run establishes exact PAF equality on these fixtures. It does not certify a hard node-memory bound or equivalence for every dataset.

**Next experiment.** Keep RMA as the baseline. Instrument uncapped task/band byte histograms during a count traversal of the prefix factors; include both neighboring blocks when evaluating an item. Estimate the live set for candidate bounded generation epochs and the fraction of oversized items before building another store. In this file run the largest sampled node usage already appeared at adapter/count/plan; earlier lifetime changes are necessary for a larger reduction. A direct task/block partition writer could avoid the full mapped scatter. Compare its buffered write volume and any extra product traversals against this 3.50 GB read baseline before extending to primates or human.

### Reproduce

From this research checkout on Perlmutter, run the following once for a new clean revision. The script takes the small6 input and both patch-matched PAF references from previous jobs; its four `PGA_*_STEM` / `PGA_*_REF` overrides accept equivalent local fixtures.

```bash
bash jobs/spgemm/stage-build.sh
export PGA_BUILD="$SCRATCH/pga-spgemm-build-$(git rev-parse HEAD)"
cp jobs/spgemm/monitor.py "$HOME/pga-jobs/spgemm/"
cd "$HOME/pga-jobs/spgemm"
job=$(sbatch --parsable 05_seed_store.sbatch)
/usr/bin/python3.11 monitor.py --output "$SCRATCH/seed-store-$job.tsv" "$job"
```

`PGA_SEED_FILE_DIR` selects an existing directory visible to every MPI rank. Rank 0 creates a unique file, all ranks open it, then rank 0 unlinks the name and reserves the extent. Rank regions are page-aligned. The read barrier follows flush/unmap, and workers close their own descriptors when done. `PGA_SEED_ITEM_BYTES` is an optional positive raw item limit in file mode. For job 62634079, shared scratch holds a root PASS marker and per-step logs under `pga-spgemm-62634079/{small6-file,small6-limit,yeast7-rma,yeast7-file}`. The `[seed-store]` lines give pre/post RSS in KiB; `[align]` gives logical fetch bytes/times. Node peaks are sampled and include background usage. Use within-job comparisons; PR #22's yeast7 allocation had a different node count and different filesystem timings.

## Human f=100 placement

The separate census on 62637838 measured 10.57 TiB of producer data, 11.50 TiB of halo-expanded fetches and a largest worker item of 1,048,049,704 bytes at 128 ranks. At 16 nodes the busiest producer node maps 688.77 GiB before block reordering finishes. File-backed pages can be written back and reclaimed, but the prototype has no bound on that working set. The priority is bounded, direct partitioned writes through planning. Existing worker-item sizes fit a much smaller budget than the producer map. Focused file-backed regressions on 08f01b0 passed the independent small6 f=10 reference and the f=2 empty case in job 62637239. The 32-node file-backed pilot is job 62661834, gated on completed, matching RMA outputs. [Full placement analysis](https://github.com/SakshamDiwan/DistributedPanGA/blob/research/human-f100-feasibility/docs/agent/human-f100.md)

## Bounded producer epochs

The opt-in prototype builds a stable anchor index of selected product rows (16 bytes per selected occurrence). It releases the unused 128 MiB adapter prefix table. A first grouped traversal aggregates uncapped band counts across producers, applies the scheduler's cap of 30 **after** aggregation and retains a cost per task. Local half-million-key packets and deterministic owner stripes keep this pass independent of a full wire-seed array. Each anchor's histogram is released before the next. The owner hash rejects growth beyond 2 GiB of table capacity per rank, with additional transient memory for rehash and receive packets. No seed data or band histogram is written to disk.

The global costs determine the ordinary batches, giants and target. The code packs **whole** plan units in task order using the sum of their maximum producer counts. Each epoch publishes at most the configured wire-byte budget per rank. Within each range it evaluates only the indexed anchors that overlap the range. Shared boundary anchors can be revisited; preflight rejects more than eight fill visits to an anchor. Every emitted task slice must end at its counted offset. The native histogram of that epoch independently checks the factor-derived task costs. Workers retain the original target, block widths, complete neighboring halos, cost priority within an epoch and atomic MPI work claims. Each giant finishes all of its groups in one epoch and undergoes whole-giant cleanup before the epoch is released. The shared genome and alignment output stream live across epochs, with one final sort and merge. An empty relation produces empty output; an indivisible one-unit relation or oversized unit is rejected. Cross-epoch claims are synchronized, so idle workers cannot steal from the next epoch.

The producer window and its largest local giant reorder temporary each fit the epoch budget. The local native band vector, owner exchange/merge, worker strand buffers and sort space have separate lifetimes. Owner input is limited to four epoch budgets plus 64 MiB before allocation. Raw alignments and final cleanup still depend on the data. A single raw worker item above its own budget fails explicitly. Splitting individual bands without preserving their context would change alignment semantics.

### Placement estimate from the human census

At 128 ranks and a **1 GiB producer budget per rank**, the largest full human batch or giant task has at most 1,048,163,766 bytes (80,627,982 × 13 for the largest task; the largest batch is bounded by the 1,048,049,704-byte maximum queue item). Each complete scheduler unit thus fits the producer threshold even before dividing it across ranks. The default 256 MiB worker limit would reject the measured largest halo. Use a worker limit of at least 1,048,049,704 bytes for this placement.

The projected working set is **179.96 GiB/node on 16 nodes** and **129.42 GiB/node on 32**, with the same 128 producers. These are estimates. The calculation carries the largest measured pre-fill rank RSS, at most 1.365 GiB/rank for the compact row index, a 1 GiB window, 3.829 GiB worker capacities, up to 2.675 GiB histogram/collective workspace and another 2 GiB/rank for MPI and replicated structures. It adds the measured startup OS usage, the 28.88 GiB shared genome and a 16 GiB/node allowance for data-dependent chaining and cleanup. It permits overlap of the previous epoch's worker capacities with the next epoch's planning. The separate global histogram pass has explicit hash and exchange limits; the comparable 16-node census peaked at 77.82 GiB. Job 62691595 subsequently exercised the human packing and replay preflight. The measured 10.57 TiB full producer floor still rules out 16 nodes for the original RMA path.

Recompute with `python3 jobs/spgemm/project_epochs.py "$SCRATCH/pga-spgemm-62637838/merge.err"`. The planning-only results below quantify the packing for this rank count.

### Fixture measurements

| Yeast7 f=100, 2 nodes × 4 ranks | Job | Epochs | Max producer MiB/rank | Peak RSS GiB/rank | Sampled node peak / increase GiB | Wall s |
|---|---:|---:|---:|---:|---:|---:|
| RMA | 62634079 | 1 | 420.17 | 0.886 | 33.95 / 2.67 | 19.14 |
| Shared file | 62634079 | 1 | 420.17 | 0.827 | 32.42 / 2.96 | 44.67 |
| 32 MiB producer budget | 62691239 | 14 | 31.52 | ≥0.608 | 28.23 / 1.72 | 22.16 |
| 64 MiB producer budget | 62691468 | 7 | 63.02 | 0.659 | 27.56 / 1.81 | 22.14 |

The 32 MiB run cut maximum producer storage by **92.5%** and took 3.02 s longer than RMA. The 64 MiB run reduced measured peak rank RSS by **25.6%** versus RMA. Absolute whole-node samples include other system use. The increase column takes the maximum of each host's peak minus its own startup sample. The 32 MiB executable reset process high-water accounting between epochs; its reported rank RSS is a lower bound. The 64 MiB executable preserves the full high-water mark. Each cell is one trial; allocation and cache differences affect time and sampled memory.

All four runs produced 387,984,509 seeds and all 332,904 independently validated sorted PAF rows. The epoch runs reproduced every producer count, 28,322 tasks, 37 giants, 5,074 blocks, 4,646 queue items, 3,495,097,341 fetch bytes and the 10,493,640-byte largest item. Each anchor participated in at most two fill epochs. The global planning pass took 1.92 s (32 MiB) and 1.89 s (64 MiB). Small6 at 2 ranks matched all 24 fixed-reference rows and 13,930 seeds in two epochs with a largest producer window of 29,582 bytes; it took 2.15 s versus 1.64 s for the saved file run. Job 62691468 also passed empty f=2 output, explicit rejection of a one-byte producer or worker budget, and fixed-reference default/file smoke tests. A separate ASan/UBSan test split the tasks at varying offsets and matched all 27,456 exact wire records over 682 synthetic cases. Use `jobs/spgemm/epoch_metrics.py RUN_DIR ...` for the table rows.

### Exact producer ranges and primates4

Yeast7 f=50 job **62693983** compared all ten integer fields of every published range, separately on each of eight producers, after removing the epoch base offset. The fields identify global first/last task, giant status/group, core-band limits, halo block limits, relative byte offset and length. All 4,716 items per producer matched native FastGA for both budgets, including 153 giant windows per producer. All three outputs matched all 185,710 fixed-reference PAF rows. This complements the sanitizer test of the actual emitted wire bytes.

| Yeast7 f=50 | Epochs | Max fill visits/anchor | Producer MiB | Peak rank / node GiB | Wall s |
|---|---:|---:|---:|---:|---:|
| Native FastGA RMA | 1 | — | 371.39 | 0.827 / 28.99 | 16.65 |
| SpGEMM, 32 MiB | 12 | 2 | 31.66 | 0.611 / 28.23 | 18.16 |
| SpGEMM, 64 MiB | 6 | 2 | 63.08 | 0.661 / 28.51 | 16.69 |

Primates4 f=10 job **62691240** matched the fixed reference (1,547,869 rows), every producer count, and the saved native queue metrics (1,117,927,570 seeds, 17,411 tasks, 9,442 items, 18,713,773,903 halo-inclusive bytes, largest item 495,559,812 bytes). At 16 ranks on one node the 128 MiB budget produced seven epochs and at most two fill visits per anchor. The producer high-water mark dropped from 739.59 to 121.30 MiB. Sampled peak node usage **increased** from 51.50 to 54.65 GiB (host-start increments 25.84 and 29.75 GiB). Maximum reported rank RSS was 4.518 and ≥4.520 GiB respectively; job 62691240 used the pre-accounting-fix build. These single trials ran in separate allocations.

| Primates4 phase, seconds | RMA SpGEMM 62617333 | Bounded SpGEMM 62691240 |
|---|---:|---:|
| Wall including launch/conversion | 327.55 | 84.13 |
| Factor build / seed count | 0.313 / 0.627 | 0.329 / 0.648 |
| Global epoch planning / fill | 0 / 3.187 | 5.773 / 4.175 |
| Window costs / split | 2.691 / 3.033 | 3.168 / 3.302 |
| Queue publication, claims and waits / fetch | 6.714 / 0.762 | 3.072 / 0.972 |
| Seed sort / alignment including sort | 8.275 / 43.168 | 9.750 / 47.441 |
| Giant cleanup / final sort and merge | 1.725 / 4.300 | 17.299 / 0.232 |
| PAF conversion | 200.363 | 0.254 |

Stage times are maxima after summing each rank's epochs. Sorting is contained in alignment. Global epoch planning is rank zero's elapsed time. These columns cannot be summed to reconstruct wall time. The conversion difference dominates this wall comparison; the measured alignment and cleanup phases were slower with epochs. Reproduce stage accounting with `jobs/spgemm/epoch_stages.py RUN_DIR ...`.

Mixed-producer job **62694227** emitted 12 directed seeds with **26 of 32 ranks empty**. Normalized item ranges matched native on all ranks, including the six active producers, and sorted PAFs matched. This supplements the globally empty relation in 62691468.

### Human packing measurement

Job **62691595** ran the bounded planner from bb16ad0 on eight CPU nodes with 16 ranks per node. All 128 local seed totals matched census 62637838. At a 1 GiB producer cap it planned **102 epochs**, visited each anchor at most **twice during fill**, and measured a largest planned producer window of **1,036,894,677 bytes**. The global epoch planning phase took 258.49 s; Slurm elapsed was 5 min 40 s. The largest sampled whole-node usage was **129.89 GiB on the eight-node planning placement**. No seeds were filled and no PAF was generated. Repacking the fixed rank order onto 16 nodes, sums of individual rank maxima give a conservative upper bound of **7.30 GiB/node** for simultaneous producer payloads alone (3.70 GiB on 32 nodes). Phase-specific workspace, genome, worker sort and cleanup are additional. The later 16-node full run below measured peak memory through conversion.

### Primates14 end-to-end validation

Job **62691241** matched all **4,578,682** complete fixed-reference PAF rows, including multiplicity (SHA-256 `759ba01fabe5a8cc7010079038c20d247903c5bad86f82ea9c1e99127429e44e`). The saved RMA run and bounded run agreed on every producer count, 4,532,398,958 directed seeds, 7,126 tasks, 15,211 queue items, 115,362,251,521 fetched bytes and the 910,897,702-byte largest item. The 128 MiB budget packed 14 epochs, with at most three fill visits per anchor.

| Primates14 f=10 on 2 nodes × 16 ranks | RMA 62617336 | Bounded 62691241 |
|---|---:|---:|
| Largest producer allocation, MiB | 1,530.49 | 123.67 |
| Peak rank RSS, GiB | 9.118 | ≥8.378 |
| Sampled node peak / increase over startup, GiB | 88.60 / 61.89 | 80.01 / 54.55 |
| End-to-end wall, s | 747.54 | 1,050.93 |
| Global epoch planning / count, s | 0 / 1.126 | 8.028 / 1.106 |
| Fill including window setup / cost / split, s | 8.844 / 7.022 / 6.934 | 12.716 / 8.379 / 7.401 |
| Queue coordination and wait / fetch, s | 35.139 / 1.396 | 92.148 / 1.542 |
| Seed sort / alignment including sort, s | 30.585 / 424.458 | 29.184 / 524.199 |
| Whole-giant cleanup / final sort and merge, s | 44.328 / 6.240 | 562.747 / 5.544 |
| PAF conversion, s | 178.701 | 2.350 |

The largest producer shrank 91.9%; sampled node peak fell 9.7%; wall time grew 40.6%. Cleanup includes collective waiting. Maxima can come from different ranks and overlap. One trial per configuration and the early build's between-epoch RSS reset limit attribution.

### Human preflight at the full-run placement

Job **62693841** passed on 16 nodes × 8 ranks in 5 min 16 s. All 128 producer totals matched the census and every epoch had identical task boundaries across ranks. It planned 102 epochs with at most two fill visits per anchor. The minimum, median and maximum of each rank's largest planned window were 816.867, 895.009 and 988.860 MiB. The largest concurrent producer payload was **7.297 GiB per node**. The largest halo-expanded worker item from the independently replayed census was 1,048,049,704 bytes; admission used this exact worker limit.

The highest sampled whole-node usage in the preflight was **69.62 GiB**, during distributed sorting. The interval ending at global band aggregation peaked at 48.35 GiB, with a largest within-host increase of 0.095 GiB over index completion. This is an interval measurement including existing data and OS usage; it cannot isolate histogram allocator capacity. Preflight did not generate a PAF or allocate worker and raw alignment buffers. Admission job **62694423** passed against the **179.96 GiB/node full-run estimate**. For comparison, the materialized 32-node SpGEMM baseline (62692860) finished in 2,830.60 s, reached 424.00 GiB/node, matched the census and produced 21,625,819 PAF rows. Its sorted output supplies the full-run comparison baseline.

### Sanitized complete MPI path

Jobs **62695845** and **62710017** stopped during GDB schema loading. Both were real UBSan findings before seed generation. Punctuation records do not append to the vendored ONE schema definition order, so saving a comment at `nDefn−1` could address index −1. The first fix ties the comment to an actual appended definition. The next diagnostic was a zero-field memcpy with a null destination. The parser now skips that copy. Empty giant-group payload copies are guarded, while their order and headers are retained. The vendor base is FastGA 178afcb, `ONElib.c` Git blob 82cd5f8dcf783cd2b77f63c8b69064f661bc47d2.

Patched executable **92e64ae** (job **62710156**, 2 ranks, 32 KiB epochs) finished with exit 0:0, matched all 24 independent small6 f=10 PAF rows and produced no ASan/UBSan diagnostics. The gate checks the entire log for recoverable UBSan diagnostics as well as requiring a successful process exit. The existing packed-record alignment exemption and disabled MPI leak detection apply. The scientific human and primate trials used the revisions recorded in their build manifests; the sanitizer fixes were validated on small6.

### Where the primates14 slowdown occurs

Each epoch has its own dynamic queue. A rank that finishes the last item it can claim enters whole-giant cleanup while a peer can still be aligning a large item. The first collective in cleanup exchanges per-destination payload sizes. The original `clean_s` measures wall time from just before packing to just after cleanup returns. It includes this collective, payload exchange, owner-side work and frees. There is no entry barrier.

| Across epochs, seconds | RMA 62617336 | 128 MiB 62691241 |
|---|---:|---:|
| Mean cumulative timed worker service per rank | 410.32 | 408.85 |
| Sum of slowest worker service in each epoch | 425.39 | 896.88 |
| Mean arrival-skew proxy (difference above) | 15.07 | 488.03 |
| Mean cumulative observed cleanup wall | 20.75 | 493.70 |
| Largest cumulative observed cleanup wall on one rank | 44.33 | 562.75 |

Service includes claim, locate, fetch and alignment. The proxy omits uninstrumented gaps, including window unlocks. The increase in average cleanup (+472.95 s) tracks the increase in this proxy (+472.96 s). The cost of waiting for stragglers recurs at each epoch boundary. These logs support that explanation but cannot partition MPI wait and owner CPU directly. End-to-end timings also include a 176 s difference in PAF conversion between allocations.

| Sampled whole-node peak by interval, GiB | RMA | 128 MiB |
|---|---:|---:|
| Distributed sort | 88.60 | 77.53 |
| Seed fill | 68.76 | 76.68 |
| Alignment | 84.02 | 80.01 |
| Giant cleanup | 86.21 | 79.54 |

Sort already approaches the bounded peak before any seed window exists. The largest local exchange staging capacity was 1.60 GiB in either run. During bounded alignment, retained adapter payloads totaled 29.27 GiB and factors 8.21 GiB across the 32 ranks. The shared genome and reverse complement cost 5.26 GB per node. A worker could fetch a 0.85 GiB item and its observed per-rank sort-array high-water was up to 0.85 GiB. These capacities have different lifetimes and cannot be added to obtain RSS. This explains why the 91.9% producer reduction yielded a 9.7% reduction in sampled whole-node peak for primates14.

Job **62711683** completed all three modes on the same two nodes at 16 ranks per node (e680025, Slurm elapsed 36:06). Each matched all 4,578,682 corrected-reference sorted PAF rows, including duplicates. Both bounded modes matched every producer total and all task, item, block, fetch and largest-item metrics. Optional `PGA_PROFILE_CLEANUP=1` records wall time and calling-thread CPU with no additional MPI synchronization.

| Primates14 f=10, matched profiling | RMA | 128 MiB epochs | 512 MiB epochs |
|---|---:|---:|---:|
| Epochs / maximum fill visits per anchor | 1 / — | 14 / 3 | 4 / 2 |
| Largest producer, MiB/rank | 1,530.49 | 123.67 | 493.48 |
| Peak rank RSS, GiB | 9.615 | 8.382 | 8.384 |
| Sampled whole-node peak, GiB | 93.36 | 85.64 | 92.79 |
| Largest increase over each host's startup sample, GiB | 58.75 | 52.45 | 62.75 |
| Distributed sort / alignment / cleanup interval peaks, GiB/node | 83.54 / 89.74 / 93.36 | 85.64 / 84.59 / 84.40 | 83.64 / 91.55 / 92.79 |
| Largest reserved cleanup payload capacity, MiB/rank | 1,749.17 | 1,078.45 | 1,262.12 |
| End-to-end pipeline wall, s | 503.45 | 1,046.99 | 583.93 |
| Global epoch planning / factor build / count, s | 0 / 0.41 / 1.11 | 7.99 / 0.41 / 1.12 | 8.03 / 0.41 / 1.12 |
| Fill with window setup / cost / split, s | 9.18 / 7.16 / 7.56 | 12.53 / 8.31 / 7.37 | 11.04 / 7.78 / 7.39 |
| Queue coordination and wait / fetch, s | 32.96 / 1.56 | 92.16 / 1.75 | 55.96 / 1.44 |
| Seed sort / alignment including sort, s | 35.50 / 422.69 | 35.04 / 517.61 | 29.97 / 443.21 |
| Whole-giant cleanup / final sort and merge / conversion, s | 45.00 / 1.58 / 1.44 | 573.49 / 5.59 / 2.40 | 85.91 / 2.47 / 1.80 |

The stage times in this table are maximum per-rank sums across epochs. Global epoch planning is the rank-zero elapsed time. Whole-node interval marks follow the node leader, and reserved capacity includes the raw group, send, receive and joined payloads. Neither measurement isolates the resident bytes of any one allocation.

| Mean cumulative seconds per rank | RMA | 128 MiB epochs | 512 MiB epochs |
|---|---:|---:|---:|
| Worker service | 407.69 | 407.97 | 408.69 |
| Queue arrival-skew proxy | 15.88 | 487.94 | 61.85 |
| Whole-giant cleanup wall | 21.22 | 493.59 | 67.28 |
| MPI size exchange wall | 15.88 | 487.99 | 61.87 |
| Payload exchange and receive setup wall | 0.16 | 0.41 | 0.24 |
| Local cleanup CPU, including packing | 5.18 | 5.18 | 5.17 |

The MPI size exchange accounts for 472.12 of the additional 472.37 mean seconds labelled cleanup at 128 MiB. Its elapsed time tracks the arrival-skew proxy. Local work consumes essentially the same CPU in every mode. The 512 MiB budget recovered 85% of the 128 MiB time penalty and finished 16.0% behind RMA. It cut peak rank RSS by 12.8%, while absolute sampled node peak fell by 0.6% and the largest increase over startup grew by 4.00 GiB. The 128 MiB run delivered the lowest sampled node peak (8.3% below RMA) and took 2.08× as long as RMA. Distributed sort set its whole-run peak before epoch fill. These three single trials show where the budget trades runtime for memory. Use the larger budget if rank RSS is binding and there is enough node memory. For a tight whole-node limit, use a measured smaller budget and account for the sort-stage floor.

Matched conversion took 1.44 s under RMA, compared with 178.70 s in the older RMA allocation. The single-allocation runtime comparison avoids attributing this historical conversion difference to epochs. A future scheduler experiment could spread predicted heavy items across epochs while preserving complete units, producer bounds, halo ranges and the anchor replay limit.

For an eventual automatic selector, use exact placed producer counts and stage-specific worker, genome, sort and cleanup memory plus reserve. Native RMA is the candidate when that model comfortably fits; otherwise preflight the bounded budgets and choose the largest validated budget that fits. No automatic selection was enabled. A budget that reduces producer capacity can still increase total node usage, as observed on primates4.


### Independent FastGA comparison

Job **62711840** (one CPU node, 1 min 49 s) built standalone FastGA and ALNtoPAF twice with GCC 14.3.0 and the upstream Makefile. Both builds used a git archive of upstream 178afcbba2f79abc1686e3bd2b8a916969467e83. The only source difference in the second build was ONElib.c from fa7ebea. Fresh complete alignments and conversions were byte-identical after sorting on small6 and yeast7. For the two larger fixtures, both new converters independently read the archived original alignments from 59709627 and matched the original PAF multisets. The original PAF file hashes also match the fixture manifests.

| Dataset | f | Pristine FastGA rows | Bounded rows | Pristine only | Bounded only |
|---|---:|---:|---:|---:|---:|
| small6 | 10 | 24 | 24 | 0 | 0 |
| yeast7 | 100 | 332,904 | 332,904 | 0 | 0 |
| primates4 | 10 | 1,547,485 | 1,547,869 | 218 | 602 |
| primates14 | 10 | 4,577,556 | 4,578,682 | 528 | 1,654 |

Counts include duplicates and every PAF field (`LC_ALL=C`, `comm -23/-13`). The primate bounded outputs predate both parser guards. They match the independent reference built with the existing self-straddle coordinate correction in FastGA.c. The differences above therefore predate the vendor change. This experiment reran standalone alignment on small6 and yeast7 and reused archived standalone alignments on primates. No independent human f=100 PAF is available. Full hashes, binaries and build commands are preserved in `$SCRATCH/pga-spgemm-62711840`. The first attempt (62711531) stopped in pristine FastGA at FastGA.c:5082 while indexing the contig permutation after padding small6 to 16 threads. The successful job used two threads for small6 and eight for yeast7. [Reproduction script](https://github.com/SakshamDiwan/DistributedPanGA/blob/research/streamed-seed-groups/jobs/spgemm/14_onelib_ab.sbatch)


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

SpGEMM cut pipeline wall by 14.4% with nearly the same memory peak. Its combined seed-kernel time was 60.8% lower. The native-kernel peak was 23.12 GiB below its 448.46 GiB/node projection. These comparisons use one allocation per mode. All three human PAFs agree across the two DistributedPanGA kernels and the two storage/placement configurations. An independent standalone FastGA f=100 reference remains unavailable. The 32-node file-backed job **62692862** and collector **62692916** await completion.

### Human producer budget sensitivity

The recorded 16-node preflight gives exact payloads for each producer in each of the 102 epochs. Summing consecutive sets of these epochs preserves the original scheduler units and gives the following producer capacity estimates. Host sums use eight ranks per node in the tested block placement.

| Consecutive epochs combined | Resulting epochs | Largest producer, GiB/rank | Concurrent producer payload, GiB/node |
|---:|---:|---:|---:|
| 1 (executed) | 102 | 0.966 | 7.297 |
| 2 | 51 | 1.846 | 14.081 |
| 4 | 26 | 3.638 | 27.861 |
| 8 | 13 | 7.134 | 54.923 |

This calculation models the existing boundaries joined in order. The greedy planner at a larger budget can choose different boundaries. The estimates cover seed payloads only. More live giant results and cleanup exchange buffers can grow as epochs are combined, and the queue mixes a different set of long and short items. The four-epoch primates14 result motivated the 4 GiB human preflight.

Planning-only job **62716729** ran the original human binary (ecc6efd) on 16 nodes × 8 ranks. It completed in **5:16** and reproduced all 128 census totals across **26 epochs** with identical boundaries across ranks. Every budget check passed. The largest producer window was **3,906,741,657 bytes** (3,725.759 MiB), and maximum simultaneous producer payload was **27.861 GiB/node**. At most two fill visits per anchor are planned. The new greedy boundaries differ from the consecutive-epoch estimate, even though the rounded payload peaks agree.

| Planning metric | 1 GiB 62693841 | 4 GiB 62716729 |
|---|---:|---:|
| Epochs / max fill visits per anchor | 102 / 2 | 26 / 2 |
| Planned simultaneous producer payload, GiB/node | 7.297 | 27.861 |
| Global epoch planning, s | 236.043 | 240.329 |
| Sampled planning peak, GiB/node | 69.618 | 89.931 |
| Largest increase over each host's startup sample, GiB | 43.869 | 44.823 |
| Full alignment model, GiB/node | 179.96 | 203.96 |

Distributed sort set the peak in both planning jobs. Differences in startup memory account for most of the change in the raw peak. The live-set model increases by 24 GiB, which is eight ranks times the added per-rank budget of 3 GiB. Cleanup and runtime at 4 GiB still require full-run evidence. The 1 GiB workload remains the verified 16-node configuration. File control 62692862 was queued for resources with no scheduled start at collection.
