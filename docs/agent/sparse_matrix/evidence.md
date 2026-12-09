# Architecture audit evidence — load-balancing update

Current audited main: `f3423551b5d222072a102f5cacad583e0a33e74a` (also
`origin/debug-fastga`). Previous audit baseline: `5c1be75`, now `origin/main-backup`.
The new main descends from the earlier report baseline and replaces the
FastGA-order branch rather than merging it. The research branch was rebased
onto this main so its PR diff contains research deliverables and the handoff,
not restored production code. A local pre-update research branch preserves the
previous audit; the user's original dirty R3 checkout is untouched. PR #21
remains closed for the user's test purposes.

The implementation previously unavailable is now source-inspected. The original
`DistributedPanGA-1.pdf` is still unavailable. No unpublished design is inferred.
The current bundled report's `alg-alignment.tex` still describes length-product
pair ownership, and `src/AGENTS.md` still says FREQ cannot be overridden. Both
are stale relative to the executable driver.

## Commit-pinned source map (source-inspected)

| PDF key | Source and substantive finding |
| --- | --- |
| C1 | [src/extract.c#L85](https://github.com/SakshamDiwan/DistributedPanGA/blob/f3423551b5d222072a102f5cacad583e0a33e74a/src/extract.c#L85): Whole-contig base-count split and serial (12,8) syncmer scan remain unchanged. Forward [j,j+40) stores j; reverse [j-28,j+12) stores j+12. Inclusive position width, strand in the contig high bit, tie fall-through and sentinel rules remain binding. |
| C2 | [src/dsort.c#L182](https://github.com/SakshamDiwan/DistributedPanGA/blob/f3423551b5d222072a102f5cacad583e0a33e74a/src/dsort.c#L182): build_owner_map globally counts 65,536 8-base bins; bins above max(1,floor(total/P)/8) are refined into 256 12-base units. Deterministic cumulative cuts preserve whole 12-base groups. run_stage2 at line 546 retains extraction through exchange and sort; +1 receive sentinel and semantic LCP/seam repair remain. Legacy NUM_BUCK=1024 helpers remain for tests, not active ownership. |
| C3 | [src/kmer_adapter.c#L6](https://github.com/SakshamDiwan/DistributedPanGA/blob/f3423551b5d222072a102f5cacad583e0a33e74a/src/kmer_adapter.c#L6): Same copied suffix/mask/LCP/payload adapter and 2^24 int64 cumulative index (128 MiB/rank). Adapter remains live through counting, task-plan setup and the fill pass. Cache is separately allocated/freed on each merge invocation. |
| C4 | [src/fastga_pipeline.c#L237](https://github.com/SakshamDiwan/DistributedPanGA/blob/f3423551b5d222072a102f5cacad583e0a33e74a/src/fastga_pipeline.c#L237): new_self_merge_thread retains the longest-neighbor LCP interval, strict < f cutoff, masks after frequency, anchor-identity exclusion, A sign clearing and B sign retention. It now counts Task_Seed_Counts or writes Seed_Fill_Base with cursor[tix]++; byte 0 = length | (opposite_strand ? 0x80 : 0). |
| C5 | [src/pga-mpi-merge.c#L822](https://github.com/SakshamDiwan/DistributedPanGA/blob/f3423551b5d222072a102f5cacad583e0a33e74a/src/pga-mpi-merge.c#L822): align_with_queue globally builds tasks, reuses local counts as fill cursors, allocates the entire local seed window exactly, verifies fill endpoints, then frees adapter/cursors. Producer seeds remain until collective window release after giant cleanup and stageb_end. No active contig_assignment_build/RankForPair path or int8 world-size cap. |
| C6 | [src/fastga_pipeline.c#L1483](https://github.com/SakshamDiwan/DistributedPanGA/blob/f3423551b5d222072a102f5cacad583e0a33e74a/src/fastga_pipeline.c#L1483): stageb_process retains fetched item copies in two strand buffers, each at least item len, clears type flag, reimports/sorts by pair and diagonal, and chains/extends via search_seeds/align_contigs. A fetched item buffer plus both strand buffers gives ~3W raw-seed capacity before the sort array and alignments. stageb_end frees these capacities; stageb_cleanup copies one giant joined raw block before overlap cleanup. |
| C7 | [src/task_plan.c#L82](https://github.com/SakshamDiwan/DistributedPanGA/blob/f3423551b5d222072a102f5cacad583e0a33e74a/src/task_plan.c#L82): Tasks are directed (type,anchor,partner), ordered anchor/type/partner. Driver lines 296-297 fix 512 items/rank and band cost cap 30. compute_window_costs at 522 sums global band counts then caps each band. Giant tasks exceed fair/512, are split into 64..8192 blocks, and get cost-grouped windows with one neighboring block on each side. This is cost balancing, not a byte bound. |
| C8 | [src/run_cmd.c](https://github.com/SakshamDiwan/DistributedPanGA/blob/f3423551b5d222072a102f5cacad583e0a33e74a/src/run_cmd.c): Driver at 1359 retains time-limited ALNtoPAF, stderr and .paf.partial on error, collective exit 4. Final correctness requires content comparison as well as exit status. |
| C9 | [R3 report at 37014f1](https://github.com/SakshamDiwan/DistributedPanGA/blob/37014f1/docs/agent/r3-extract-sort-report.md): This main has not incorporated the separate R3 branch 37014f1 / PR #20. Its earlier-extraction-free and MPI_Alltoallv_c results are historical branch evidence, not current driver behavior. |
| C10 | [src/fastga_pipeline.c#L881](https://github.com/SakshamDiwan/DistributedPanGA/blob/f3423551b5d222072a102f5cacad583e0a33e74a/src/fastga_pipeline.c#L881): The skipped self-straddle branch now zeroes abpos, aepos, bbpos and bepos, removing the old stale-value dependency. FastGA-order source/hooks are absent from current main. The proper alignment oracle is FastGA with the same fix, not the historical unmodified gold. This audit does not execute new end-to-end comparisons. |

## Scheduling, lifetimes and communication (source-inspected)

- `task_counts_init` allocates 2*C*C int64 counts = **16*C^2 bytes/rank**.
  `build_task_plan` briefly allocates equally large global counts. Local counts
  later become fill cursors. Global tasks/items are replicated on every rank;
  PlanTask is 24 bytes and PlanItem 32 bytes on this LP64 build layout.
- Seed storage is allocated with MPI_Win_allocate: s times all local emitted
  seeds. Fill writes in anchor/type/partner task order, checks every endpoint,
  then frees cursor counts and adapter. The two-pass rewrite removes growing
  SeedUnit capacities and whole-destination N/C redistribution, but **does not
  stream seed generation** or bound producer storage.
- Node-shared sequences use MPI_Win_allocate_shared on node-local leaders,
  synchronized before reads. Genome padding totals G+8*C bytes; default RC
  doubles this. PGA_SHARED_RC=0 uses one shared genome and a private complement
  buffer when needed. Shared pages must be counted once per node, not once per
  rank in an RSS sum.
- Band cost setup scans all local seeds, uses an 8-byte band temporary for the
  largest local task, and an initial 2^20-entry BandRec array (24 MiB). It sorts
  records by task%P owner, exchanges them with chunked_alltoallv, k-way merges
  complete received runs, sums each band and caps the summed count at 30.
  Temporary local/global cost arrays and replicated plans add memory.
- Giant tasks use 64..8192 band blocks based on estimated work; local seed
  pieces are reordered with a temporary sized to the largest local giant
  piece. Window groups own starting-band intervals and fetch one neighboring
  block on both sides. Their cost target does not cap seeds in a dense band.
- Each producer exposes 16 bytes of (start,length) metadata per queue item in
  a second RMA window; this is a local O(Q) table rather than a P-by-Q table.
  A rank-0 counter provides queue claims via MPI_Fetch_and_op. Workers fetch
  all source fragments of one item via MPI_Get, in <=1-GiB calls, into an
  item-sized buffer. This chunk limit does not limit the item allocation.
- `stageb_process` allocates both orientation buffers to item len, regardless
  of the actual orientation split, plus an h-byte-per-seed sort buffer for
  the larger orientation. Capacities persist up to the largest prior item.
  Private worker storage therefore includes B_local + ~3W + (h/s)*W_strand,
  plus alignment state, replicated metadata and retained raw results. This
  describes allocated buffers, not a measured RSS formula.
- Group_Raw grows while processing a window group, then group_results.raw
  retains copies for all locally finished groups. cleanup_giants routes raw
  results to giant%P, materializes send/receive buffers, joins each giant's
  groups in band order, and stageb_cleanup copies the joined block again.
  Costs and worker items alone cannot bound this output-memory floor.
- Seed/item windows are collectively freed only after giant cleanup and
  la_sort/la_merge; the shared genome is freed afterwards. Even a worker that
  has finished its items must retain its producer seeds for other readers.
- Main requests MPI_THREAD_MULTIPLE and defaults MPICH_ASYNC_PROGRESS=1.
  Actual progress, RMA synchronization, shared-sequence correctness, giant
  halos and global cleanup were source-inspected, **not executed** here.
- PGA_FREQ now reads the environment (default 10, values <2 rejected).
  A synthetic native body call at f=0/1 bypasses that parser. NTHREADS remains 1.

## Memory arithmetic and measurement caveats (established, not performance runs)

For G=15,506,373,130 and C=1,422 from the historical human dataset, the current
shared-genome allocation is 31,012,769,012 bytes (28.88289 GiB) per node with RC,
or half without RC. Each dense task-count array is 32,353,344 bytes
(30.85455 MiB), and local+global counts briefly occupy 61.70911 MiB/rank.
The full local seed array is s*n_local, s=13 for that dataset's payload widths.
These are allocation calculations for the current code, **not measurements of
current f=100 or of 16-node fit**. Queue metadata/cost arrays, high-water worker
buffers and raw alignment cleanup are additional.

The new node sampler in driver lines 165-251 uses MemTotal-MemAvailable,
samples once per second, and marks stage endpoints. It includes OS and other
node use and can miss short peaks; it is not process RSS. Its `_gb` fields are
computed as procfs KiB / 1e6: multiply a logged value by 1e6/2^20 for GiB, or
by 1.024 for decimal GB. Comparing the raw `_gb` number directly with bytes
would be a unit error. Raw procfs totals or corrected node fields are preferable
for the capacity decision. Historical [pr1] seed send/receive metrics are now
zero compatibility placeholders; use [align] local_seeds / fetched_bytes /
max_item_bytes and node marks for this pipeline.

## Mathematical derivation (established for the stated relation)

For any sorted strings, the LCP with a nonadjacent string is bounded above by
an adjacent LCP in the direction of that string. If both endpoints share a
prefix of length d, every lexicographically intermediate string shares it.
Thus the maximum LCP to another occurrence equals the maximum of the two
adjacent LCPs, with absent neighbors ignored. Duplicate words naturally give
length 40. If the maximum is below 12, the sampled merge emits nothing.

At the chosen maximum d, the contiguous prefix interval contains the anchor
and precisely its maximum-LCP partners. The C state machine's interval scan
rejects on hgh >= low + f*entry_width, before mask/self filtering. The
independent upstream/new-GIX function and local function are both tested
against this interpretation; a proof covering every C state-machine invariant
remains future work.

Keep one L row per occurrence; each selects at most one (length,prefix) label.
Put its length in that entry, and put 1 in R for eligible matching occurrences.
Ordinary multiplication has at most one contributing term per output cell,
so its value is exactly that anchor's selected length. Remove only occurrence
identity diagonal entries; serialize with side-table coordinates and original
strand equality. This proves the matrix product equals the defined prefix join.
It does not independently prove full FastGA alignment equivalence.

With f>2, each accepted row has at most f-2 partners. For the historical human
record total n=11,439,544,067, a deliberately loose global f=100 output bound is
`13*n*98 = 14,573,979,141,358` bytes (14.57 decimal TB), before indices, sort
arrays, send/receive duplication or MPI staging. This worst-case algebraic
bound is **not an estimate of actual output** and cannot establish a 16-node
fit. Actual degree distributions and largest pair runs are needed.

A generic semiring is not required for occurrence rows. Contig aggregation
would need multiplicity-preserving bags of every occurrence pair/length;
a scalar count, Boolean result or capped number of position pairs is not exact.
A formal bag algebra would require associative addition and distributive
multiplication, deterministic serialization after aggregation, and explicit
occurrence-identity diagonal removal. Avoid claiming a proposed tuple operator
is a valid semiring without specifying and checking these laws.

## H1: historical log re-analysis (executed read-only, no new HPC runs)

Source: `/global/u2/h/hsc53/pga-report-results-order/results.tsv` and
`hsapiens90/n4-r{32,64}/rep{1,2,3}/merge.err` below that directory.
All six logs were read on 2026-12-03 by `memory_audit.py` (and the equivalent
initial exploratory calculation). All per-stage `reset_ok` values were 1.
Reported numbers are maximum over ranks and repeats, not simultaneous
component sums or node peaks. Logs are not copied or modified by this PR.

| Four-node configuration | Stage-2 peak GiB/rank | Largest N send GiB | Largest C send GiB | Redistribution peak GiB/rank | Alignment peak GiB/rank |
| --- | ---: | ---: | ---: | ---: | ---: |
| 32 ranks (8/node), three repeats | 21.81267 | 0.06931 | 0.06754 | 0.62706 | 0.89984 |
| 64 ranks (16/node), three repeats | 13.41658 | 0.03500 | 0.03414 | 0.33636 | 0.89208 |

Original run provenance: 2026-11-17, source 6032f52 per existing state/report
notes, jobs 61449321-61449326, all six table rows rc=0 and gold=MATCH.
The historical `jobs/human/07_report_sweep.sbatch` at 5c1be75 records cc environment (cpu, no darshan),
--cpu-bind=cores, c=256/ranks_per_node, OMP_NUM_THREADS=1, merge NTHREADS=1,
FastGA reference T32, PGA_SCRATCH_DIR on Lustre. Historical main's hardcoded FREQ=10 and
CLI are unchanged in that source lineage. Stage RSS uses VmHWM resets, with
explicit overall_peak reporting; external MaxRSS can be misleading after
these resets. No new compilation or gold/PAF comparison was performed here.
Historical dirty state, compiler/MPI version, expanded compile command,
full executable hash and GDB hash were not independently recovered from these
saved summaries, so these figures are contextual evidence rather than a new
fully specified reproducible performance benchmark.

Dataset: hsapiens90.chr6 masked concatenation, 15,506,373,130 bases and 1,422
contigs as read directly from logs. Tracked
`jobs/human/MANIFEST.hsapiens90-chr6.txt` identifies Zenodo
10.5281/zenodo.7937947 and records:

- Input FA.gz SHA-256: `93269604dbfeda1c123f132bd1f75798036a7075ab6cc0f37149283ea5925e3d`
- Gold PAF SHA-256: `ac407ae36ac748c787117bcbc354be652b5277c0a02685b04f9a4e7ed8af47c6`

These two hashes are provenance read from the manifest, not recomputed over
large input/gold files in this session. Saved-log SHA-256 hashes were recomputed:

```
results.tsv                 6818f0d00fdd97e75d369889341636e59c7d06946178c73e88176a8c926780d3
n4-r32/rep1/merge.err        29004c3fe81f58ca2d79f8ecfcb6ea27bc3ef14fd0d36745575cd130e91c7eb0
n4-r32/rep2/merge.err        31fcbda3723f8495af6763f92706b52761819b45bc94d29684cc96e962192083
n4-r32/rep3/merge.err        ee5084d7260dee61d1d7977b4276a642a936c87b88c4ffe6b4a9b34fe3e574be
n4-r64/rep1/merge.err        c813fda2c56fdc7e2d4337e247cabbb451a7d791c004ebf47444a529fd4bc7f8
n4-r64/rep2/merge.err        55a7acb0341249f65ca48634639b31720d28187ade9bcc7c1c2c5b4e2a88a3b1
n4-r64/rep3/merge.err        771a7568bb0dc675abf0fdb8066f5d5a962c999cb0ee5974f1dcef9ccf39a504
```

## Native oracle provenance (executed after the update)

- Current main full commit: `f3423551b5d222072a102f5cacad583e0a33e74a`;
  fastga_pipeline.c SHA-256:
  `6ba2e343fb7f8de3cb2aa0d47ca2d26e3b683789913c04c0f1b6461039145a00`.
- Historical main 5c1be75 fastga_pipeline.c SHA-256:
  `a2456852ea20b5d2845223fa1ffb3a5c82281fc1ee10ee1c95e11b331511f22d`.
- Upstream FastGA source commit `178afcbba2f79abc1686e3bd2b8a916969467e83`,
  FastGA.c SHA-256:
  `4a25158b00308fff6e12fbd443f9e17355b0ff2bc4c97da71f53caa4c970c479`.
  The tested upstream self-merge does not include or test the alignment fix.
- Python 3.11.7; GCC 14.3.0 with `-std=gnu11 -O1 -g
  -fsanitize=address,undefined -fno-omit-frame-pointer`. Synthetic LP64 shim,
  four position bytes / two contig bytes, 300 contigs, one thread/destination.
- **12 unittest methods pass**, including current task-format high-bit checks.
  600 randomized cases also agree with the all-pairs reference under row blocks
  1,2,7. Current native body: 678 inputs / 22,752 raw records match, counts and
  every fill endpoint checked, sanitizers clean. Historical and upstream bodies
  each match 678 / 22,752 under their original wire encodings, sanitizers clean.
- Current count/fill runs use the actual body twice, with prefix-summed task
  offsets in anchor/type/partner order. Native count histograms are compared
  with expected task multiplicities, and fill cursors with starts+counts.
  The shim's dense count arrays and output allocation replace the true MPI
  driver. Byte equality is a seed-level claim, not scheduler/PAF validation.
- PDF regenerated as exactly five pages and all five PNG renders inspected.
  No new Slurm jobs, MPI queue tests, real-GDB extraction or PAF runs were made.

## Follow-up items (recorded, no production edits)

- Correct or document node-sampler `_gb` units separately; use converted
  figures for the 16-node memory decision.
- The allocation guard defect recorded in the historical normal-path
  search_seeds no longer applies: current shared-genome setup removed those
  allocations. Do not propose a fix against obsolete line numbers.
- Existing report/agent documentation needs a separate architecture refresh;
  it still describes static pair ownership, unmodified gold and fixed FREQ.
- Obtain current f=100 source/build/input/bug-fixed-reference hashes, rank/node
  placement, producer seed counts, max-item bytes and giant cleanup volume
  before quantifying a 32-to-16-node memory reduction.
