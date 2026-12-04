# Occurrence-level sparse product on Perlmutter

## Experiment

Base `f342355` and measured executable source `fbf494d`. The same Cray `cc` executable runs with either `PGA_SEED_KERNEL=fastga` (default) or `spgemm`. Both use the existing prefix ownership, adapter, two-pass task layout, dynamic RMA alignment queue, giant-window cleanup and converter. Each configuration uses one trial per kernel with matching placement.

**Representation.** For sorted occurrence row i, the only possible entry of L has value d, the maximum LCP with either immediate neighbor. Its column is (d, prefix of length d). Select d ≥ 12 only when the containing run has strictly fewer than f occurrences including the anchor, counted before masking. The selected length fits in one byte per occurrence. For each depth the product stores the sorted half-open runs of selected columns as rows of Rᵀ. Each run has two native-size endpoints. The strand, position, contig and mask reside in the borrowed adapter. Applying the depth-specific mask lazily represents holes in the run. This avoids a separate occurrence index for each member of every nested prefix.

**Product.** A cursor per depth maps a nonzero L entry to its unique Rᵀ row in sorted order. Each eligible member except the identical occurrence contributes one directed seed of length d. The first product increments dense task counts. The second scatters into the preassigned task cursors and encodes orientation in the high bit of the length. Both factors survive between passes and are freed immediately after fill. The mathematical product has no numerical collisions because L has at most one column per row. Task counts can still contain many identical wire records, so both passes preserve multiplicity.

**Validation.** All ten repository unit targets passed. PR #21's 12 Python test methods passed. The extended sanitizer harness exercised each C kernel on 682 cases, including f=10/50/100, equal-to-cutoff and f−1 duplicate runs, nested prefixes, masked endpoints and both orientations. All 27,456 native records matched the occurrence oracle for each kernel. Counts and ending cursor positions matched for each task. The full task-ordered byte streams also matched between kernels. The synthetic wire fixture has four position bytes and two contig bytes. End-to-end trials exercise widths derived from the actual GDB. The current production adapter sets its mask byte to zero, so nonzero masks are tested in the native harness.

## Correctness gate on small6

On job 62614166 the 48 kb fixture produced 24 full PAF lines at f=10 under each kernel, at one and two ranks. Both matched the independently generated fixed reference (SHA-256 `e7fdfaa70b2f92ef41ebca17133044fc3188acc5fbfaa25a27d88bf08848b507`). The directed relation contained 13,930 seeds across 52 tasks.

## Human chr6 decision

The previous human extraction counted 11,439,544,067 occurrences. At f=100 a 13-byte native seed and a maximum of 98 directed partners per anchor give a loose 14.57 TB aggregate producer-window ceiling. The shared genome and its reverse complement consume 28.88 GiB per node. Worker items, halo fetches, strand buffers, sort space and raw giant results add rank-local peaks. The capped band-cost target provides no upper bound on item bytes. The explicit factors add storage during count and fill and do not reduce the size or lifetime of the producer window. Historical four-node f=10 RSS belongs to a different implementation. Neither that observation nor the ceiling establishes a safe 16-node placement for f=100. A 32-node run also needs an estimate of actual output and skew before allocating it.

[Source-level memory model and historical input provenance](sparse_matrix/evidence.md) · [Build, submission and metrics](../../jobs/spgemm/README.md)
