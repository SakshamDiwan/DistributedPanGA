# Resolved TODOs and coauthor notes

Archive of review boxes removed from the manuscript because their work is
complete or superseded. Each entry keeps the original LaTeX wording, the
roadmap step, the resolution and the evidence. Boxes still in the
manuscript are open work. Partly completed boxes stay in the text,
rewritten to list only what remains; they are listed at the end.

Audit date: 8 December 2026 (Harshaan). No experiments were run for this
audit.

## Archived

### 1. Alignment claim contradicted by the 64-rank human run (R1)

- **Location:** `sec/alignment.tex`, after "by design each rank produces
  FastGA's alignments". This file is not `\input` by `main.tex`; its
  content now lives in `sec/algorithm.tex`.
- **Original:**

  ```latex
\todo[R1]{``By design each rank produces FastGA's alignments'' is contradicted
by the 64-rank human run. Either prove it and find the bug, or weaken the
claim.}
  ```

- **Resolution:** done. The missing alignment was a bug in released FastGA:
  a value left over from one alignment could change the next, so FastGA's
  output depended on task order, and Giglio processes tasks in a different
  order. With a one-line fix to FastGA, every Giglio run matches it.
- **Evidence:** Section 6.2 (`sec/results.tex`, "Every Giglio run produces
  the same alignments as the fixed FastGA"): yeast7, primates4.chr6,
  primates14.chr6 and hsapiens90.chr6 at f=10, and hsapiens90.chr6 at f=50,
  from 8 to 512 ranks, as sorted PAF; trace points match on the four f=10
  inputs. Roadmap "Updates, 2 Dec 2026", R1 done. Still open under R1 and
  kept in the roadmap: report the bug upstream and merge the fix.

### 2. Length-product map is the weak point (R4)

- **Location:** `sec/alignment.tex`, end of file (not compiled).
- **Original:**

  ```latex
\todo[R4]{The length-product map is the weak point: on primates14.chr6 the
slowest rank takes 1,170--1,394\,s while the most expensive pair costs
773\,s (Section~\ref{sec:results:scaling}), so the map loses up to
1.6$\times$ on top of the unsplittable-pair bound.}
  ```

- **Resolution:** superseded. The length-product pair-to-rank map was
  replaced by a per-task cost estimate, a dynamic queue with a shared
  counter, and splitting of large tasks across ranks with exact output.
- **Evidence:** Section 6.3 (`sec:results:balance`) and Table 3: the
  slowest rank's aligning time is at most 1.05 times the average on every
  dataset (6.59 before on primates14.chr6); primates14.chr6's alignment
  stage went from 1,153.7 s to 249.9 s at 64 ranks. Roadmap "Updates,
  2 Dec 2026", R4 done.

### 3. Yifan: missing alignment at 64 ranks may be a race (R1)

- **Location:** `sec/results.tex`, Section 6.2, after the paragraph on the
  FastGA bug.
- **Original:**

  ```latex
\yifan[R1]{Missing one alignment in the rank-64 case is weird. It makes me feel
there may be a race or something that could also affect the rank-4 runs.}
  ```

- **Resolution:** answered by the cause found under R1 (entry 1): the
  missing alignment came from FastGA's order-dependent state, not from a
  race in Giglio. The fixed FastGA and Giglio agree as sorted PAF at every
  rank count tested, 8 to 512, and repeated runs under the dynamic queue
  give identical output. The 4-rank case Yifan mentions is not in this
  comparison.
- **Evidence:** as for entry 1; Section 6.6 correctness (Table 6), where
  repeated hsapiens90.chr6 runs at f=50 on 8, 16 and 32 nodes all match the
  same 7,652,088-row output. Yifan should confirm this closes the concern;
  restore the note if not.

### 4. Stage-time sum exceeds the 512-rank run (R1)

- **Location:** `sec/results.tex`, $f=100$ paragraph.
- **Original:**

  ```latex
\todo[R1]{Provisional explanation of the 1,294.94\,s stage sum against
the 1,278.5\,s run; confirm with Saksham how these stage times were
measured.}
  ```

- **Resolution:** done (9 December). `pga-mpi-merge` reduces each stage time
  with `MPI_MAX` and reports their sum (`src/pga-mpi-merge.c`, the timing
  reduction before `pga-mpi-merge.timing.csv`), so the sum of per-stage
  maxima can exceed the wall time. The paragraph now uses the certified
  run, whose stages sum to 1,298.96 s against 1,285.11 s.
- **Evidence:** source-inspected; wave 62902345 step `w32n-rma`
  (`pga-mpi-merge.timing.csv`, `seconds`).

### 5. Fill the 32-node, 16-rank stage columns (R5)

- **Location:** `sec/results.tex`, before Table `tab:human-stages`.
- **Original:**

  ```latex
\todo[R5]{Fill the four 32-node, 16-rank columns from the queued runs
(\texttt{epoch\_stages.py}) and describe them here.}
  ```

- **Resolution:** done (9 December). Columns filled with
  `jobs/spgemm/epoch_stages.py`, which reproduces the published 16x8 native
  column exactly; a paragraph describes them.
- **Evidence:** wave 62902345 steps `w32n-rma`, `w32s-rma`, `w32n-run`,
  `w32s-run`; all four PAFs match the reference.

### 6. Replace the uncertified 21-minute f=100 figure (R1)

- **Location:** abstract review box (`main.tex`), `sec/introduction.tex`,
  `sec/discussion.tex`, `sec/results.tex`.
- **Original (introduction):**

  ```latex
\todo[R1]{Uncertified 512-rank runtimes. The 21-minute $f=100$
figure is to be replaced by the native materialized 32-node, 16-rank run of
Table~\ref{tab:human16} once it passes (agreed with Saksham); the
3.4-minute $f=50$ figure still needs its job record and PAF check
(Section~\ref{sec:results:human}).}
  ```

- **Resolution:** the $f=100$ part is done (9 December): the abstract,
  introduction, discussion and results now cite the certified native
  materialized run, 1,285.11 s (21.4 minutes). The $f=50$ part stays open in
  each box, now noting that the run predates the `ALNtoPAF` fix (PR #29).
- **Evidence:** wave 62902345 step `w32n-rma`, build f11a445; PAF SHA-256
  and row count match the reference.

## Partly completed, updated in place

These remain in the manuscript; only the finished part was removed.

| Location | Tag | Done | Left |
|---|---|---|---|
| `main.tex` abstract review | R1 | Saksham agreed (8 Dec) that the 21-minute f=100 figure is replaced by our native materialized 32×16 run | that run (pending); 3.4-minute f=50 figure uncertified; bounded headline after Table 7 fills |
| `sec/introduction.tex` | R1 | same agreement | same |
| `sec/discussion.tex` (Section 7.3) | R1 | same agreement | same |
| `sec/results.tex` Section 6.5 512-rank figures | R1 | same agreement | f=50 203.5 s source and PAF check |
| `sec/results.tex` Setup, rank density | R3 | f=100 measured at 4, 8 and 16 ranks per node (Section 6.6) | why 16 ranks per node in Sections 6.3–6.5; more ranks per node at f=10, f=50 |
| `sec/results.tex` Setup, repetitions | R2 | Section 6.6 reports medians of three, spread ≤ 1.0% | the rows of Sections 6.1–6.5 |
| `sec/results.tex` Section 6.4, Table 5 | R5 | total-time f=50 scaling 8–32 nodes (Table 11); f=100 from the smallest fitting node count (16×8, Table 9; 8×16 pending, Table 7) | total times for Table 5's runs; 1, 2 and 64 nodes |
| `sec/results.tex` Section 6.6 revamp plan | R5 | tables restructured | fill Tables 7, 8 and Figures 1, 2; suggestions for Tables 2, 3, 5 |
| `sec/discussion.tex` memory vs FastGA | R3 | f=50 per-node peaks measured (72.86–114.63 GiB, Table 11) | f=10 peak; GIXmake's peak; per-node and total comparison |

The original wording of these boxes is in git history (commit e089733).

## Not changed

All FRAMING, NOVELTY and Giulia notes, and the other Yifan notes, are
kept: none has an established resolution. Note N6 already says its
balancer is implemented and N7 already records the f=100 and f=50 FastGA
results; their remaining asks (exactness argument, cutoff confirmation)
are open.
