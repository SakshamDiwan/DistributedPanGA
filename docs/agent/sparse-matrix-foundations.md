# Adaptive seeds as a sparse relation
### DistributedPanGA architecture and memory foundations
**Research note · 3 December 2026 · Page 1: System overview**

DistributedPanGA self-aligns a collection of assembled genomes in one distributed pass. It shares syncmer sampling and index construction across all contig pairs, then reuses FastGA's chaining and local alignment. The scientific objective is to retain the exact seed multiset while reducing resident memory; a matrix interpretation is useful only if it preserves adaptive lengths, oriented coordinates, and occurrence multiplicity. [1,2]

## The pipeline in checked-in main
:::pipeline

**Ownership changes twice.** Whole contigs belong to extraction ranks; sorted 5-base prefix buckets belong to merge ranks; contig pairs belong to alignment ranks. A complete 12-base prefix group stays on one merge rank because a 5-base bucket is indivisible. Thus all matches of length at least 12 remain local during seed generation. [C1,C2,C4]

| Stage | Actual behavior and source anchor |
| --- | --- |
| Extract / index | Serial scan per rank; 40-mers in both orientations; global histogram; byte exchange; radix sort; semantic LCP repair. `extract.c:85`, `dsort.c:369` |
| Merge / route | Copy sorted records to adapter; select one prefix per anchor occurrence; emit N/C seed records to growing buffers per destination. `fastga_pipeline.c:245` |
| Align / output | Redistribute seeds; transform and sort by contig pair and diagonal; chain, extend, filter overlaps; merge scratch and convert to rank PAF. `fastga_pipeline.c:1388,1695` |

Output conversion uses a 600-s default timeout; any rank failure causes exit 4 and retains its `.paf.partial` and stderr. Correctness requires comparing the PAF multiset as well as exit status. [C8]

## Architecture boundary and provenance
The audit base is **main `5c1be75`** (18 November 2026), not the active checkout's `r3-extract-sort` branch (`37014f1`, draft PR #20). That branch frees extraction storage earlier and changes sorting and exchange; its report says alignment scheduling is untouched. Main already uses in-memory seeds, despite stale file-exchange comments. [C2,C5,C9]

**Saksham's newer alignment load balancer is not in the inspected refs.** Main assigns whole contig pairs by length-product weights using a deterministic least-load heap; it has no dynamic alignment-task queue. The requested `DistributedPanGA-1.pdf` was absent from the inspected repository/local research paths and a Drive title search. Its unpublished design could not be audited: no claims about its internal scheduling, splitting, or memory behavior are made here. The comparison is therefore a verified baseline plus an explicit evidence gap. [C7]

<!-- PAGE -->
# Seed generation and memory
**Page 2 · Source semantics before optimization**

## What the adaptive merge actually selects
Let the sorted, sampled oriented 40-mer occurrences be `x[0..n-1]`. Write `l[i]=LCP(x[i-1],x[i])`, measured in bases. For a non-singleton 12-base group, anchor `i` selects `d[i]=max(l[i],l[i+1])`, with missing group neighbors ignored. Equivalently, `d[i]` is its longest common prefix with any *other* occurrence, capped at 40. Its matching interval `I[i]` contains **all occurrences with prefix `x[i][:d[i]]`, including itself**. Singletons emit nothing. [C4]

The implementation tracks these intervals with `vlcp`, `rend`, `plen`, and `eorun`; its prefix-cache sentinel has LCP 11. `top=low+f*entry_bytes` and `if (hgh >= top) continue` accept only **`|I[i]| < f`**. It then skips the anchor and emits every eligible partner. It neither picks the shortest rare prefix nor shortens a rejected prefix. The verbose `nhits/2` statistic is not the raw record count. Counting precedes mask filtering: masks can suppress emissions but cannot rescue an over-frequency interval. With soft masking off, the mask limit is 41; with it on, the limit is `d[i]`. [C4]

**The `-f` boundary matters.** Main hardcodes `FREQ=10`, `NTHREADS=1`, `NPARTS=1`, and accepts only a GDB stem. Upstream FastGA parses `-f`; this report's synthetic `f=100` tests exercise the extracted merge, not an `-f 100` production run. An accepted anchor has at most `f-2` emitted partners before masks. [C4,C5]

## Allocation and lifetime map (one rank)
Let `P` be rank count, `C` contig count, and `q` payload bytes (position plus contig/strand), `r=12+q`, `a=9+q`, `s=1+2q`, and `h=2*DBYTE+contig_bytes+2`.

| Structure | Size / lifetime and overlapping copies |
| --- | --- |
| Extracted `RecordBuffer` | Starts at 2^20 records, doubles, keeps a +1 sentinel. Main retains it through stage 2; packing adds a full send copy; exchange adds received records; local rebucketing adds another receive-sized temporary. [C1,C2] |
| Adapter + merge cache | Adapter copies `n*a` bytes and adds **128 MiB** for 2^24 cumulative 64-bit prefix counts. It overlaps the sorted `n*r` records until those are freed. Cache holds `(max_12base_group+1)*a`; cache is freed at merge return, adapter immediately afterwards. [C3,C4,C5] |
| `SeedUnit` N/C buffers | `2*P` initial 1-MiB allocations; each doubles without a generation bound. Adapter and cache coexist with all generated seeds. Trim happens only after generation. [C5] |
| Exchange / receive / sort | Full send units remain until that orientation's exchange ends; N receive overlaps C send/receive. Callback exchange adds send/receive staging, bounded by twice the round budget, but full receive allocation is unbounded. Sort array is `(max(N_count,C_count)+1)*h`; both receive sets coexist initially, then each is freed after reimport. [C5,C6] |
| Pair / alignment state | Two C-by-C ownership byte maps persist; pair assignment briefly allocates C(C+1)/2 weighted 16-byte tasks. FastGA-order setup adds two temporary/persistent C-by-C presence maps. Deferred self-pair seeds are copied; contig buffers, alignment traces, overlap permutations and scratch files add workload-dependent memory. [C6,C7] |

For the human logs, `q=6`, so records, adapter entries, and wire seeds are **18, 15, and 13 bytes**. Round-bounded MPI alone does not make seed generation or consumption bounded. [H1]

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

The four off-diagonal records are `(0,1,13)`, `(1,0,13)`, `(2,0,12)`, `(2,1,12)`. For `(0,1)`, the native bytes are `0d 64000000 0000 c8000000 0180` in the prototype's four-position/two-contig-byte layout; this record belongs to C (opposite strands). At `f=3`, the second column is rejected because its interval has three occurrences; only the first two records survive.

## What must survive the algebra
Each nonzero is lifted through the occurrence side table into `[length][A payload][B payload]`. N/C uses the original strand equality; the native emitter **clears A's strand bit and retains B's**. Reverse positions are end coordinates from extraction, not canonicalized starts. Duplicate words and even identical payloads retain distinct rows and become repeated wire records; multiplicity must survive any later aggregation. [C1,C4]

A fixed-k incidence product misses unequal adaptive prefixes. Putting every ancestor prefix in both factors overcounts `(0,1)` at lengths 12 and 13. A symmetric `AA^T` adds `(0,2)` and `(1,2)`, which the actual merge does not emit. The directionality is intentional and tested.

**No custom semiring is needed at occurrence resolution.** Contig-level factors, however, require occurrence bags, lengths and orientation-aware Cartesian products with multiplicity-preserving addition. A count or a fixed-size list of positions loses exact seeds. diBELLA 2D's custom-semiring overlap formulation is relevant precedent, not a drop-in exact replacement. A matrix-free interval join avoids storing S altogether. [2]

<!-- PAGE -->
# Prototype and validation
**Page 4 · Evidence, counterexamples, and limits**

## Standalone implementation
`docs/agent/sparse_matrix/prototype.py` uses only Python's standard library (Python 3.10+). It derives adaptive lengths from adjacent sorted words, constructs L/R, exposes an ordinary sparse product for tiny examples, and yields seed triples by row blocks without materializing S. Its encoder reconstructs native N/C wire records with four position bytes and two contig/strand bytes. It also includes an all-pairs string reference that does not use the adjacent-LCP construction.

`c_oracle.py` extracts `new_self_merge_thread` **verbatim** from main and, optionally, upstream FastGA `178afcb`. A small C shim supplies sorted occurrence streams, independently computed base LCPs, masks and payloads. Main emits to native-style buffers; upstream writes to temporary files. The test compares the resulting *raw byte multisets*, separately for N and C, against the Python result. The upstream input is SHA-256 pinned. No production code is edited or linked into the prototype.

| Executed on 3 December 2026 | Actual result |
| --- | --- |
| Python semantic tests | **11/11 pass**; includes explicit matrices, cutoff boundaries, duplicate payloads, masks, strands and coordinate encoding. |
| Reproducible random cases | 300 inputs x 2 mask modes = **600 cases**; three row-block sizes (1, 2, 7) agree with the all-pairs reference and the materialized product. |
| Checked-in main C merge body | **678/678 cases match**, 22,752 raw records; ASan and UBSan report no errors. |
| Upstream `178afcb` C merge body | **678/678 cases match**, 22,752 raw records; ASan and UBSan report no errors. |

## Counterexamples the tests establish
- **Inclusive cutoff is wrong:** two identical occurrences emit no seeds at `f=2`; at `f=3` they emit two directed 40-base records. The interval count includes the anchor.
- **Shortest-rare-prefix selection is wrong:** the first two example words have a rare 12-base prefix at `f=3`, but the native merge emits length 13.
- **Symmetric/all-prefix products are wrong:** Page 3's actual seed relation is asymmetric; all-prefix incidence also counts a nested match twice.
- **Deduplication changes output:** three indistinguishable payload occurrences yield six directed records, even when their encoded bytes coincide.
- **Filtering masks before frequency is wrong:** an interval of three occurrences fails `f=3`, even if one occurrence would later be masked out.

## Scope of the exactness claim
The sorted-neighbor LCP maximum equals the all-pairs maximum by lexicographic interval contiguity; with one selected label per row, the off-diagonal arithmetic product is exactly the defined join. Native comparisons provide independent implementation evidence for this relation on the tested synthetic inputs; matching Python models alone is not the oracle.

**Still unverified:** a universal proof against every native control-flow case; real index construction and adapter/seam behavior; multi-rank routing and byte order across partitions; other payload widths; old-GIX and two-genome merges; chaining, alignments, and final PAF equality. Soft masks are tested synthetically, but production sets masks to zero. The C shim replaces the real adapter and filesystem environment; this is not an end-to-end FastGA test. Existing FastGA-order alignment dependencies remain binding. [C6,C7]

<!-- PAGE -->
# Research outlook and next steps
**Page 5 · Reduce materialization, then measure the target workload**

## Bounded memory requires a bounded consumer
A matrix-free generator can retain selected intervals as `(anchor,depth,lo,hi)` descriptors, then enumerate seeds in bounded batches. Complete 12-base groups preserve all selection decisions. Accepted row degree is at most `f-2`; total emitted seeds can still be `O(n*f)`. R has at most 29 memberships per occurrence (depths 12 through 40), but interval descriptors avoid even those explicit memberships.

A small batch is useful only if it is drained into bounded MPI staging **and** a bounded receiver. Route runs to external pair-keyed storage or process complete contig-pair batches, preserving all seeds for chaining and FastGA's self-pair ordering. Prefix batches alone cannot be aligned independently: one contig pair receives seeds from many prefixes. Large 12-base groups and a single huge contig pair remain input/consumer memory floors. Scratch must be disk-backed; compute-node `/tmp` is tmpfs. [C4,C5,C6]

| Approach | Promise and principal risk |
| --- | --- |
| Matrix-free interval batches | Removes full generated-seed buffers; keeps exact row selection. Receiver sorting/spill and deterministic collective progress are still required. |
| Blocked occurrence SpGEMM | Reuses sparse scheduling and controls output tiles; explicit R, tile assembly and skew may outweigh the interval join. Never accumulate the full S. |
| Index/buffer lifetime reduction | Directly targets measured stage-2 peaks; already researched in separate R3 PR #20. It does not by itself solve high-frequency seed expansion. |

## What the available memory evidence supports
Re-analysis of six saved human chromosome-6 runs (`6032f52`, jobs 61449321-61449326; 15.51 Gbp, 1,422 contigs; **f=10**) gives maximum stage-2 RSS of **21.81 / 13.42 GiB per rank at 32 / 64 ranks**, both on **four nodes**. At 32 ranks, largest recorded N and C send buffers are only 0.069 / 0.068 GiB; seed redistribution and alignment peaks are 0.63 / 0.90 GiB. These are historical log measurements, re-analyzed here, not new performance runs. The R3 report separately records stage-2 reductions; its numbers were not rerun here. [H1,C9]

**The 32-to-16-node `f=100` target remains unmeasured.** Main cannot express that CLI configuration; no matching workload log was located. Raising `f` changes accepted rows discontinuously, so seed volume cannot be inferred by multiplying `f=10` volume by ten. For rank placement `rho` and usable node memory H (below nominal 512 GB), require `rho * max_rank_peak + shared/tmpfs < H`. At fixed ranks, halving nodes doubles rank density; at fixed density, halving ranks can nearly double distributed input/output per rank. Main also rejects more than 127 ranks: 16 nodes x 16 ranks is currently invalid. No 16-node fit is claimed.

## Recommended experiment and next engineering steps
1. Obtain the unpublished architecture/PDF, exact `f=100` source revision, dataset hashes, node/rank placement and node-level peak logs; reconcile them with this baseline.
2. Extend the independent native seed oracle to real sampled 12-base groups and actual payload widths; compare seed bytes before testing final PAFs.
3. **Next experiment:** a research-only count-and-replay of those groups at `f=10,100`, recording accepted depths, row degrees, largest groups/pairs and projected batch peaks; no full seed product or Slurm scale run needed initially.
4. Prototype a bounded producer/exchange/pair-spill path outside production; compare full seed multisets, then PAFs, preserving order dependencies. Evaluate it against R3's index-memory baseline before a 16-node pilot.

### References and evidence key
[1] Myers, Durbin & Zhou. *FastGA: fast genome alignment*. Bioinformatics Advances 5 (2025), vbaf238. doi:10.1093/bioadv/vbaf238. [2] Guidi et al. *Parallel String Graph Construction and Transitive Reduction for De Novo Genome Assembly*. diBELLA 2D, arXiv:2010.10055, Section IV.D. [C1-C9] Commit-pinned source links and [H1] log provenance, hashes and reproduction commands are in the companion `sparse_matrix/README.md` and `evidence.md`.
