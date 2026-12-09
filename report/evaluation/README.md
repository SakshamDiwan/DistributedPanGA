# Final experimental evaluation

Audited 2026-12-06 UTC. PR #22 is c685142 (native-or-SpGEMM RMA), #23 is f74d97d (bounded SpGEMM), #24 is ddba8fb (ONE guards), and #25 is b4793af (native bounded). Literal main is f342355. Setting the native seed kernel in a research binary does not reproduce that main checkout. The older LaTeX draft and its figures target different code and mainly f=10. They provide no repetitions for the proposed scaling cohorts.

## Allocation plan

Human input is the indexed hsapiens90 chr6 fixture. Main series fixes ecc6efd and 4 GiB per producer. Use eight ranks/node and 32 logical CPUs/rank, block placement, core binding, and one stopwatch around srun through PAF conversion. Separate sorting for exact comparison is outside the stopwatch. One allocation per human repetition. The first full f=50 run establishes a DistributedPanGA comparison candidate. It requires an exact match at the second rank count before either f=50 series is reported. For f=100 use both saved complete PAFs and their verified cross-kernel agreement. Count-only and planning artifacts are never performance replicates.

| Figure | Cohort | Verified comparable trials | Initial demand |
|---|---|---:|---|
| Strong scaling / node peak | human f=50, 16 and 32 nodes, 4 GiB | 0 + 0 | Six trials after placement-specific preflights |
| Strong scaling / node peak | human f=100, 16 and 32 nodes, 4 GiB | 1 + 0 | Two at 16 nodes, three at 32 after exact cross-rank pilot |
| Budget sensitivity | human f=100, 16 nodes, 1/4/8/16 GiB | 1/1/0/0 | Reuse 1/4 GiB results. Preflight and pilot 8/16 GiB before repeats. The 4 GiB trials are shared with scaling. |
| Four-way ablation | yeast7 f=100, two nodes × four ranks, 64 MiB bounded | 1 per mode | Two matched allocations with the immutable eaa144c binary |
| Cost / MPI | yeast7 f=50 and f=100, same common placement | 0 | Matched on/off instrumentation and exact output gates |

The existing materialized human controls at 32 × 4 ranks are separate placement controls. Keep their exact comparisons as historical observations unless they receive two independent repetitions each. The 16-node f=100 materialized case fails the producer floor. First gate the 16/32-node scaling points. Add an 8-node point only after its model and actual preflight pass, and defer 64 nodes until these points establish useful scaling. A full native-streaming human run is deferred.

The initial matrix projects roughly 450–600 CPU node-hours including preflights, repetitions and one pilot at each larger budget. The 1 and 4 GiB measured anchors consumed 22.96 and 16.68 allocated node-hours. Plan on about 15–25 hours per 16-node full trial and 20–33 per 32-node full trial. Budget-trial node-hours are estimates until measured. Project balance was 1,847 CPU node-hours; scratch use was 0.516 TB of 21.99 TB, with about 14 PB filesystem free and 487,802 MiB allocated per CPU node. The separate file control and its collector remain queued. No baseline reruns or new matrix submissions preceded this audit.
