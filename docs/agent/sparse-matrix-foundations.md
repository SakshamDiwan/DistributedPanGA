# Adaptive seeds as a sparse relation
### DistributedPanGA architecture and memory foundations
**Updated for Saksham's load balancer · main f342355 · Page 1: System overview**

DistributedPanGA self-aligns assembled genome collections by sharing syncmer sampling and index construction, then applying FastGA's chaining and local alignment to matching contig pairs. This audit asks which exact seed relation must survive a memory redesign, and which buffers still grow with the workload. The mathematical formulation is unchanged by scheduling; the storage and alignment reference have changed substantially. [1,2]

## The pipeline now checked into main
:::pipeline

**Seed producers and alignment workers are decoupled.** Extraction divides whole contigs among ranks. The distributed sort assigns consecutive k-mer ranges using 65,536 eight-base bins, refining heavy bins into 12-base units. A complete 12-base group stays on one producer, preserving local adaptive-prefix decisions. Workers later fetch queue items from all producers with one-sided reads; there is no permanent contig-pair owner for alignment. [C1,C2,C5]

| Stage | Actual behavior and source anchor |
| --- | --- |
| Count / fill | Merge first counts directed (type,anchor,partner) seeds. A second identical scan fills an exactly sized, task-ordered MPI seed window on each producer. `fastga_pipeline.c:237`, `pga-mpi-merge.c:822` |
| Cost / queue | Global band counts define cost; small tasks form batches; giant tasks split into band-window groups. Workers claim items with MPI_Fetch_and_op and fetch seeds with MPI_Get. `task_plan.c`, `pga-mpi-merge.c:522,1027` |
| Align / cleanup | Item seeds split by orientation, sort by pair/diagonal, chain and extend. Giant raw results are reunited for overlap cleanup; rank output becomes .1aln then PAF. `fastga_pipeline.c:1483,1599` |

## What changed since the original audit
The current source is **f342355**, available on `origin/main` and `origin/debug-fastga`. The old audit baseline **5c1be75** used length-product pair ownership, per-destination growing seed buffers and N/C seed Alltoallv. These are replaced in the active driver. **PGA_FREQ=100 is now supported**, and the old active-path 127-rank restriction is gone. The separate R3 extraction/sort PR remains distinct. [C5,C7,C9]

**The alignment oracle changed too.** Main now clears all four path endpoints for a skipped self-straddle hit, replacing the older FastGA-order emulation. Exact PAF comparison therefore requires the corresponding bug-fixed FastGA reference, not the historical unmodified gold. This report verifies seed generation, not the new scheduler's PAF equivalence. [C10]

The previously unavailable implementation can now be audited directly. `DistributedPanGA-1.pdf` remains unavailable, and bundled paper/agent notes still describe parts of the older static architecture. Code takes precedence here. Output conversion retains the timeout, stderr, partial-output and global exit-4 behavior. [C8]

<!-- PAGE -->

# Seed generation and memory
**Page 2 · Same adaptive relation, different materialization**

## What the two-pass merge selects
For sorted sampled oriented 40-mer occurrences x, let `l[i]=LCP(x[i-1],x[i])` in bases. A non-singleton 12-base group gives anchor i the length `d[i]=max(l[i],l[i+1])`, ignoring absent group neighbors. Its interval I contains all occurrences with that prefix, **including the anchor**. Singletons emit nothing. The `vlcp/rend/plen/eorun` scan rejects `hgh >= low+f*entry_bytes`, so it accepts only **|I| < f**, then skips the anchor. It does not choose a shortest rare prefix or shorten a rejected match. [C4]

Frequency counting precedes masking. With soft masking off, eligible masks are below 41; with it on, below d. An accepted anchor emits at most f-2 partners. Main still uses one merge thread, but now reads **PGA_FREQ** (default 10; values below 2 rejected). The counting and fill passes use the same merge body. Its verbose nhits/2 statistic is not the raw record count. [C4,C5]

## Source-level allocation and lifetime map
Let P be ranks, C contigs, G total bases, q payload bytes, `a=9+q`, `s=1+2q`, and `h=2*DBYTE+contig_bytes+2`.

| Structure | Allocation, overlap and release |
| --- | --- |
| Extract / sorted records | Record width 12+q; initial 2^20 records, doubling, +1 sentinel. Main retains extraction storage through stage 2; destination packing and exchange add full send/receive copies; local rebucketing adds a receive-sized temporary. Owner-map histograms now use 8/12-base bins. [C1,C2] |
| Adapter / counts / fill | Adapter copies n*a bytes plus a 128-MiB cumulative index. Cache holds the largest 12-base group + sentinel on each pass. Dense task counts use **16*C^2 bytes/rank**; global counts briefly add another 16*C^2. Counts become fill cursors. Adapter, cache and full seed window coexist during fill, then adapter/cursors are freed. [C3,C4,C5] |
| Persistent producer seeds | MPI_Win_allocate reserves **s*local_seed_count** exactly. It removes growth slack and whole-destination redistribution, but still materializes every local seed. Storage remains readable until collective window release after alignment cleanup and .1aln merging. [C5] |
| Shared genome / cost setup | One unpacked genome per node, normally with a reverse-complement copy: **2*(G+8*C) bytes/node**. PGA_SHARED_RC=0 halves this allocation. Band histograms, exchanged/merged band records, replicated tasks/queue and giant sorting temporaries overlap resident seeds. [C5,C7] |
| Worker / giant results | A fetched item W needs one worker buffer, **two orientation buffers each sized to W**, and a sort array for the larger strand. Capacities persist across items. Giant sorting also copies the largest local giant piece. Raw group alignments accumulate, then cleanup adds send/receive/join/copy buffers. [C5,C6] |

For the historical human input, q=6: records, adapter entries and task seeds are **18, 15 and 13 bytes**. Queue items target *estimated alignment cost*, not bytes; each band contributes min(seed_count,30), and the target is total_cost/(512*P). Thus item-level execution is not a hard memory bound. Shared sequence pages also make summed rank RSS an unreliable node-memory total. [C5,C7]

<!-- PAGE -->

# The sparse-matrix formulation
**Page 3 · An occurrence relation, with annotated seed reconstruction**

## Definitions derived from the self merge
There are `n` sampled **occurrences**, not unique words or contigs. Keep a side table `o[i]=(position,contig,strand,mask)`. Let the `m` columns be distinct selected labels `alpha=(d,prefix)` whose *pre-mask* interval count is below `f`. Define `eligible(i,alpha)` by the same mask rule as the C merge. [C4]

```
L in N^(n x m):  L[i,alpha] = d[i] if i selects alpha and is eligible; else 0.
R in {0,1}^(n x m): R[j,alpha] = 1 if j has alpha's prefix and is eligible.
S = L R^T in N^(n x n).
Seeds = { (i,j,S[i,j]) : i != j and S[i,j] != 0 }.
```

Each L row has at most one nonzero. Consequently the ordinary arithmetic product stores the **selected seed length**, rather than a count or a sum of several lengths. The diagonal is present in the product and must be removed by occurrence identity. Removing equal contig IDs or equal coordinates would discard legitimate self-contig or duplicate-occurrence records. If L is binary instead, S is incidence and `d[i]` must be retained separately.

## Worked example: asymmetric prefixes
All words are 40 bases. Let `P=A^12`; `x0=P+AC+A^26`, `x1=P+AG+A^26`, `x2=P+T+A^27`. Their positions/contigs/strands are `(100,0,+)`, `(200,1,-)`, `(300,2,+)`. At `f=4`, the selected lengths are `(13,13,12)`. Order the columns as `(13,A^13)` and `(12,P)`:

:::matrix

The four off-diagonal records are `(0,1,13)`, `(1,0,13)`, `(2,0,12)`, `(2,1,12)`. For `(0,1)`, the current task bytes are `8d 64000000 0000 c8000000 0180` in the prototype's four-position/two-contig-byte layout; the high bit marks C (opposite strands). At `f=3`, the second column is rejected because its interval has three occurrences; only the first two records survive.

## What must survive the algebra
Each nonzero is lifted through the occurrence side table into `[length][A payload][B payload]`. The native emitter **clears A's strand bit and retains B's**. It additionally encodes opposite-strand type in bit 7 of the length byte; consumers recover length with `byte & 0x7f`. Reverse positions are end coordinates from extraction, not canonicalized starts. Duplicate words and even identical payloads retain distinct rows and become repeated wire records; multiplicity must survive any later aggregation. [C1,C4]

A fixed-k incidence product misses unequal adaptive prefixes. Putting every ancestor prefix in both factors overcounts `(0,1)` at lengths 12 and 13. A symmetric `AA^T` adds `(0,2)` and `(1,2)`, which the actual merge does not emit. The directionality is intentional and tested.

**No custom semiring is needed at occurrence resolution.** Contig-level factors, however, require occurrence bags, lengths and orientation-aware Cartesian products with multiplicity-preserving addition. A count or a fixed-size list of positions loses exact seeds. diBELLA 2D's custom-semiring overlap formulation is relevant precedent, not a drop-in exact replacement. A matrix-free interval join avoids storing S altogether. [2]


<!-- PAGE -->

# Prototype and validation
**Page 4 · Native count/fill evidence, with scheduler limits**

## Standalone implementation and updated oracle
The standard-library Python prototype derives adaptive lengths from adjacent sorted words, constructs L/R, exposes the tiny ordinary product, and yields seed triples in row blocks. Its side-table encoder supports both the historical separate N/C format and **the new orientation flag in the length byte**. An independent all-pairs string reference checks the relation; it is not treated as a FastGA oracle.

`c_oracle.py` extracts `new_self_merge_thread` **verbatim** from the audited source. For f342355, the shim first runs the actual counting pass, builds prefix offsets in the driver's anchor/type/partner task order, then runs the actual fill pass. It checks per-task counts and cursor endpoints, and compares full emitted byte multisets against the Python task-format encoder. The same inputs exercise legacy main 5c1be75 and SHA-256-pinned upstream FastGA 178afcb as controls. No production sources are modified.

| Executed for this update | Actual result |
| --- | --- |
| Python semantic / encoding tests | **12/12 pass**; adds explicit high-bit orientation/length recovery checks to the existing matrices, cutoff, masks, strands and multiplicity cases. |
| Reproducible random cases | **600 cases**, from 300 inputs x two mask modes; row-block sizes 1, 2, 7 agree with the all-pairs reference and materialized product. |
| Current C count + fill | **678/678 cases match**, 22,752 records; task counts and every fill cursor agree; ASan/UBSan clean. |
| Legacy / upstream C controls | **678/678 cases and 22,752 records per body** match their historical wire encoder; ASan/UBSan clean. |

## Counterexamples remain relevant
- **Inclusive cutoff:** two identical occurrences emit nothing at f=2; at f=3 they emit two directed length-40 records. The anchor contributes to frequency.
- **Shortest rare prefix:** the first two worked-example words have a rare 12-base prefix at f=3, but both native scans select length 13.
- **Symmetric/all-prefix products:** the actual relation is asymmetric; adding every ancestor prefix also counts a nested match twice.
- **Deduplication:** three indistinguishable payload occurrences yield six directed records, even when their serialized bytes coincide.
- **Mask-first counting:** three occurrences fail f=3 even when one would later be masked out. Filtering it before counting wrongly emits seeds.

## What is proved, tested and still open
Lexicographic interval contiguity proves that the maximum adjacent LCP equals the maximum over other occurrences. One selected label per L row makes the off-diagonal product exactly the defined prefix join. Independent native comparisons establish finite implementation evidence for both current passes, including raw bytes and task cardinalities; they do not prove every native state-machine case.

**Not executed:** real-GDB extraction/adapter tests, multi-rank RMA queue execution, giant-window boundary/halo cleanup, node-shared sequence validation, or final PAF comparisons. The shim replaces streams and storage and fixes payload widths to four position/two contig bytes. Old-GIX and two-genome merges remain out of scope. Synthetic f=0/1 cases call the merge body directly; the production environment parser rejects them.

**Reference boundary:** f342355 zeroes stale self-straddle endpoints and removes the previous order hooks. Matching seed multisets does not establish that split-window chaining and global giant cleanup reproduce bug-fixed FastGA alignments. The bundled report's old gold/timing tables are historical, not validation of this new scheduler. [C5,C6,C10]

<!-- PAGE -->

# Research outlook and next steps
**Page 5 · Measure persistent seeds, worker copies and giant cleanup**

## Where blocking now fits
The new count/fill path already removes destination-buffer growth and writes seeds once into exact-size producer storage. Workers fetch one queue item at a time, but **every producer still retains all its seeds**. A future matrix-free interval generator should therefore replace or page the seed window, while preserving task counts, offsets and each giant's block ranges. Merely reducing MPI_Get chunk size leaves both the full producer window and full fetched item allocated. [C5]

| Candidate | Opportunity / main risk |
| --- | --- |
| Paged task/block seed store | Keep bounded producer pages behind the existing task interface. Requires coordinated publication, RMA lifetime/progress and safe eviction after all possible halo reads. |
| Byte-aware queue items | Bound fetched item and orientation/sort copies, alongside cost balancing. A dense low-cost band or giant piece may exceed the budget; splitting must preserve chained windows and global cleanup. |
| Matrix-free interval replay | Store (anchor,depth,lo,hi) descriptors and regenerate requested blocks, avoiding full S. More scans or a block index may be needed; repeated halo fetches amplify work. |

## Initial 32-to-16-node feasibility analysis
For the historical 15.51-Gbp input, the current default shared genome alone is **31.01 decimal GB/node (28.88 GiB)**; without shared RC it is 14.44 GiB. This is allocation arithmetic, not a measurement of f342355. At C=1,422, one dense task-count array is 30.85 MiB/rank; local/global counts briefly total 61.71 MiB/rank, before replicated tasks and queue metadata.

A useful node model is `shared_genome + sum(private_rank_allocations) + scratch/system_headroom`. Per worker, private allocations include persistent local seeds B, approximately **3*W** for the fetched item and two strand capacities, plus a sort array `(h/s)*W_strand`, and retained raw results/cleanup copies. Cost target total_cost/(512*P) is not a byte cap. At fixed ranks, halving nodes doubles rank density while each node still needs its shared genome. At fixed density, halving ranks can increase B and item sizes. No 16-node fit follows from scheduling alone. [C5,C6]

The six previously audited **f=10, four-node** logs retain their historical 21.81/13.42-GiB maximum stage-2 RSS at 32/64 ranks. They predate this source and cannot measure its RMA/shared-genome peaks. Main now supports **PGA_FREQ=100** and no longer uses the int8 pair-owner map, removing two earlier blockers. A matching 32-node f=100 baseline is still needed. The new one-second MemTotal-MemAvailable sampler can guide this measurement; it includes system usage, can miss short peaks, and needs its KiB/1e6 log scale converted before comparison with rank RSS or bytes. [H1,C5]

## Recommended next experiment and engineering steps
1. Record f342355 build/input/bug-fixed-reference hashes and the actual 32-node f=100 placement. Collect producer seed bytes, max item bytes, node peaks and largest giant cleanup volumes.
2. **Next experiment:** replay real prefix groups at f=10,100 to project B, byte-skew and halo-expanded W at the proposed 16-node rank layout, without materializing the full seed relation.
3. Validate current count/fill on real sampled groups, then test split-window/halo boundaries and giant cleanup against **bug-fixed FastGA PAFs** at multiple rank counts.
4. Prototype bounded producer storage and byte-aware items outside production; include shared-genome and raw-result floors before requesting a 16-node pilot.

### References and evidence key
[1] Myers, Durbin & Zhou. *FastGA: fast genome alignment*. Bioinformatics Advances 5 (2025), vbaf238. doi:10.1093/bioadv/vbaf238. [2] Guidi et al. *Parallel String Graph Construction and Transitive Reduction for De Novo Genome Assembly*. arXiv:2010.10055, Section IV.D. Commit-pinned [C1-C10] source links, [H1] historical provenance, hashes and reproduction commands: companion `sparse_matrix/README.md` and `evidence.md`.
