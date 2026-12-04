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
