# Architecture audit evidence

Inspected 2026-12-03. Baseline commit
`5c1be759aba59b8bb2da3318f41ece8f265569f1`, remote default `origin/main`.
The original checkout remained on `r3-extract-sort` `37014f1`, with `.gitignore`
modified and untracked binaries, bytecode and a fixture symlink. Work was
isolated in `/tmp/pga-sparse-foundations` on a new branch; those changes were
preserved. `git fetch origin`, local/remote branch listings, relevant file
history and the PR list were inspected. R3 PR #20 is a separate draft.

## Commit-pinned source map (source-inspected)

| PDF key | Source and substantive finding |
| --- | --- |
| C1 | [extract.c:85](https://github.com/SakshamDiwan/DistributedPanGA/blob/5c1be759aba59b8bb2da3318f41ece8f265569f1/src/extract.c#L85), [work_split.c](https://github.com/SakshamDiwan/DistributedPanGA/blob/5c1be759aba59b8bb2da3318f41ece8f265569f1/src/work_split.c), [pack.c](https://github.com/SakshamDiwan/DistributedPanGA/blob/5c1be759aba59b8bb2da3318f41ece8f265569f1/src/pack.c), [record.c](https://github.com/SakshamDiwan/DistributedPanGA/blob/5c1be759aba59b8bb2da3318f41ece8f265569f1/src/record.c): whole-contig base-count partition, serial per-rank scan; (12,8) syncmer ties fall through; forward [j,j+40) stores j, reverse [j-28,j+12) stores j+12; inclusive maximum coordinate sizing and high contig bit for strand. |
| C2 | [dsort.c:369](https://github.com/SakshamDiwan/DistributedPanGA/blob/5c1be759aba59b8bb2da3318f41ece8f265569f1/src/dsort.c#L369), [sort.c:59](https://github.com/SakshamDiwan/DistributedPanGA/blob/5c1be759aba59b8bb2da3318f41ece8f265569f1/src/sort.c#L59), [chunked_exchange.c:85](https://github.com/SakshamDiwan/DistributedPanGA/blob/5c1be759aba59b8bb2da3318f41ece8f265569f1/src/chunked_exchange.c#L85): Allreduce 1,024 bucket counts, identical deterministic contiguous ownership; destination packing; MPI_BYTE exchange; first-byte rebucket temporary and four-thread msd_sort; recalc_all_lcps; Allgather finds nearest nonempty predecessor and repairs the seam. Main retains local extraction capacity through both exchange and local sort. |
| C3 | [kmer_adapter.c:6](https://github.com/SakshamDiwan/DistributedPanGA/blob/5c1be759aba59b8bb2da3318f41ece8f265569f1/src/kmer_adapter.c#L6), [kmer_adapter.h](https://github.com/SakshamDiwan/DistributedPanGA/blob/5c1be759aba59b8bb2da3318f41ece8f265569f1/src/kmer_adapter.h): seven suffix bytes + mask + semantic LCP + payload; cumulative index counts prefix <= p, 2^24 int64 entries = 128 MiB per rank. Wrapper clones share storage. No FastK/FastGA struct casts. |
| C4 | [fastga_pipeline.c:245](https://github.com/SakshamDiwan/DistributedPanGA/blob/5c1be759aba59b8bb2da3318f41ece8f265569f1/src/fastga_pipeline.c#L245): new_self_merge_thread, vlcp/eorun control flow, strict hgh >= top cutoff; masks after counting; skip pointer-identical anchor; N/C from original signs; A sign temporarily cleared for serialization then restored; nhits/2 affects logging, not emitted bytes. [self_adaptamer_merge:418](https://github.com/SakshamDiwan/DistributedPanGA/blob/5c1be759aba59b8bb2da3318f41ece8f265569f1/src/fastga_pipeline.c#L418) allocates largest whole 12-base group plus sentinel per thread. |
| C5 | [pga-mpi-merge.c:223](https://github.com/SakshamDiwan/DistributedPanGA/blob/5c1be759aba59b8bb2da3318f41ece8f265569f1/src/pga-mpi-merge.c#L223), [driver setup:394](https://github.com/SakshamDiwan/DistributedPanGA/blob/5c1be759aba59b8bb2da3318f41ece8f265569f1/src/pga-mpi-merge.c#L394), [seed_buffer.c](https://github.com/SakshamDiwan/DistributedPanGA/blob/5c1be759aba59b8bb2da3318f41ece8f265569f1/src/seed_buffer.c): adapter copies then sorted records freed; adapter/cache overlap growing destination buffers; adapter freed after merge; buffers trimmed; N then C redistributed; full receive malloc before exchange; send units freed at exchange end. One-rank shortcut transfers ownership without copying. FREQ=10 and NTHREADS=NPARTS=1. |
| C6 | [fastga_pipeline.c:1388](https://github.com/SakshamDiwan/DistributedPanGA/blob/5c1be759aba59b8bb2da3318f41ece8f265569f1/src/fastga_pipeline.c#L1388), [pair_sort_search:1695](https://github.com/SakshamDiwan/DistributedPanGA/blob/5c1be759aba59b8bb2da3318f41ece8f265569f1/src/fastga_pipeline.c#L1695), [align_contigs:576](https://github.com/SakshamDiwan/DistributedPanGA/blob/5c1be759aba59b8bb2da3318f41ece8f265569f1/src/fastga_pipeline.c#L576): reimport converts positions to diagonal/antidiagonal; sorts partner/band/anti within anchor-contig panels; chaining uses CHAIN_BREAK=2000 and CHAIN_MIN=170; Local_Alignment extends; overlap filtering and la_sort/la_merge write .1aln. N/C receive buffers freed after respective reimports. Deferred self-pair runs get private copied seeds. |
| C7 | [contig_assignment.c:58](https://github.com/SakshamDiwan/DistributedPanGA/blob/5c1be759aba59b8bb2da3318f41ece8f265569f1/src/contig_assignment.c#L58), [fastga_order.c:344](https://github.com/SakshamDiwan/DistributedPanGA/blob/5c1be759aba59b8bb2da3318f41ece8f265569f1/src/fastga_order.c#L344), [search_seeds_ordered:1184](https://github.com/SakshamDiwan/DistributedPanGA/blob/5c1be759aba59b8bb2da3318f41ece8f265569f1/src/fastga_pipeline.c#L1184): pair weights descending length-product, (i,j) ties, least-load heap with rank ties. int8 owner maps cap ranks at 127. Upstream self-hit path depends on previous bepos; hooks preserve FastGA's pair-order value via MPI prerequisite messages. This is ordering emulation, not the unpublished load balancer. |
| C8 | [run_cmd.c](https://github.com/SakshamDiwan/DistributedPanGA/blob/5c1be759aba59b8bb2da3318f41ece8f265569f1/src/run_cmd.c), [driver conversion:602](https://github.com/SakshamDiwan/DistributedPanGA/blob/5c1be759aba59b8bb2da3318f41ece8f265569f1/src/pga-mpi-merge.c#L602): external ALNtoPAF with timeout, stderr capture, .partial on failure and global exit 4. Final comparison must check PAF content. |
| C9 | [R3 report at 37014f1](https://github.com/SakshamDiwan/DistributedPanGA/blob/37014f1/docs/agent/r3-extract-sort-report.md), [PR #20](https://github.com/SakshamDiwan/DistributedPanGA/pull/20): source/docs inspected, results not rerun. Reports earlier extraction free, 1,024 sort parts, heavy-part splitting and Alltoallv_c. Separately reports 32/32 gold matches and stage-2 peak human 64-rank reduction from 14.07 to 8.66 decimal GB. These are author-recorded branch results, not main's behavior. |

Important source/history distinctions:

- `docs/agent/architecture.md` and `build.md` are historically anchored at
  ce64406. Their claims about seed files and struct casts are stale on current
  main. Current code and `report/sec/saksham/impl-seeds.tex` confirm in-memory seeds.
- Extraction records retain the trailing +1 sentinel required by msd_sort.
  Get_Contig_Piece uses buffer[-1]; window/packing callers preserve the offset.
  The prototype consumes occurrences and does not test syncmer extraction.
- Main's record exchange can take a direct Alltoallv path, but **seed exchange
  supplies a fill callback**, so it uses staging even when it needs one round.
  The default round budget is 1 GiB; send/receive staging together can approach
  2 GiB. This budget does not bound full generated or received seed buffers.
- Main sort/record peak, omitting small metadata: approximately
  `extraction_capacity + max(send_bytes + received_bytes + staging,
  2*received_bytes)`. Adapter peak is received_records + adapter_entries +
  128 MiB. Merge peak is adapter + cache + growing destination capacities.
  Reallocation can transiently require old and new allocations; trimming is
  not a guarantee of immediately reduced RSS.
- Two ownership maps of C^2 bytes remain allocated until driver cleanup.
  Initial assignment has a separate transient array of 16-byte Pair records.
  FastGA-order initialization adds local and global presence arrays, each C^2
  bytes; local presence is freed after Allreduce. Do not model total map
  storage as only one C^2 array.
- R3's sorting benchmark can run at >=128 ranks. That does not remove the
  end-to-end alignment-side 127-rank cap.
- No unpublished scheduler code or `DistributedPanGA-1.pdf` was found among the
  inspected refs/project research paths or the Drive title query. The separate
  worktrees/branches for order reproduction and self-straddle experiments were
  identified; their alternate alignment behavior was not substituted for main.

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
`jobs/human/07_report_sweep.sbatch` records cc environment (cpu, no darshan),
--cpu-bind=cores, c=256/ranks_per_node, OMP_NUM_THREADS=1, merge NTHREADS=1,
FastGA reference T32, PGA_SCRATCH_DIR on Lustre. Main's hardcoded FREQ=10 and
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

## Native oracle provenance (executed)

- Upstream FastGA full source commit: `178afcbba2f79abc1686e3bd2b8a916969467e83`.
  [Actual self-merge source](https://github.com/thegenemyers/FASTGA/blob/178afcbba2f79abc1686e3bd2b8a916969467e83/FastGA.c#L1616).
- Upstream FastGA.c SHA-256:
  `4a25158b00308fff6e12fbd443f9e17355b0ff2bc4c97da71f53caa4c970c479`.
- Main fastga_pipeline.c SHA-256:
  `a2456852ea20b5d2845223fa1ffb3a5c82281fc1ee10ee1c95e11b331511f22d`.
- GCC 14.3.0, `-std=gnu11 -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer`;
  upstream adds `-DUPSTREAM`. Python 3.11.7. Only login-node local tests.
- 11 unittest methods pass. Native comparison: 678 inputs and 22,752 raw
  records per source body, complete N/C byte-multiset agreement, no sanitizer
  stderr. No MPI runtime, upstream binary, actual GDB or gold fixture required.
- Failures during setup: default Python was 3.6 without dataclasses; tests were
  rerun successfully using Python 3.11.7. Report renderer initially exposed an
  inline emphasis parser issue, corrected before final visual review.

## Follow-up defects (recorded, not changed)

`fastga_pipeline.c:1088` checks bseq twice after allocating aseq and bseq,
so allocation failure of aseq is not checked there. The ordered-path setup
correctly checks both. Verify the normal-path guard and propose any fix
separately. This PR does not change pipeline semantics or production
error handling. Existing order-dependent self-straddle behavior is also not
silently replaced by the alternate one-line fix on another branch.
