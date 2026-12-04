# Occurrence-level sparse product on Perlmutter

## Experiment

Base `f342355` and measured executable source `fbf494d`. The same Cray `cc` executable runs with either `PGA_SEED_KERNEL=fastga` (default) or `spgemm`. Both use the existing prefix ownership, adapter, two-pass task layout, dynamic RMA alignment queue, giant-window cleanup and converter. Each configuration uses one trial per kernel with matching placement.

**Representation.** For sorted occurrence row i, the only possible entry of L has value d, the maximum LCP with either immediate neighbor. Its column is (d, prefix of length d). Select d ≥ 12 only when the containing run has strictly fewer than f occurrences including the anchor, counted before masking. The selected length fits in one byte per occurrence. For each depth the product stores the sorted half-open runs of selected columns as rows of Rᵀ. Each run has two native-size endpoints. The strand, position, contig and mask reside in the borrowed adapter. Applying the depth-specific mask lazily represents holes in the run. This avoids a separate occurrence index for each member of every nested prefix.

For n occurrences and m accepted columns on a 64-bit rank, requested factor storage is n + 16 × sum(capacity at each depth) bytes. Each interval vector grows by roughly 1.5× and each column has at least one distinct selecting occurrence. The allocated factor payload therefore stays below or equal to n + 24m ≤ 25n bytes, excluding allocator metadata, the small fixed descriptor and transient realloc copies. A rejected high-frequency interval is scanned once per depth and carries no stored row. Count and fill revisit the accepted membership ranges.

**Product.** A cursor per depth maps a nonzero L entry to its unique Rᵀ row in sorted order. Each eligible member except the identical occurrence contributes one directed seed of length d. The first product increments dense task counts. The second scatters into the preassigned task cursors and encodes orientation in the high bit of the length. Both factors survive between passes and are freed immediately after fill. The mathematical product has no numerical collisions because L has at most one column per row. Task counts can still contain many identical wire records, so both passes preserve multiplicity.

**Validation.** All ten repository unit targets passed. PR #21's 12 Python test methods passed. The extended sanitizer harness exercised each C kernel on 682 cases, including f=10/50/100, equal-to-cutoff and f−1 duplicate runs, nested prefixes, masked endpoints and both orientations. All 27,456 native records matched the occurrence oracle for each kernel. Counts and ending cursor positions matched for each task. The full task-ordered byte streams also matched between kernels. The synthetic wire fixture has four position bytes and two contig bytes. End-to-end trials exercise widths derived from the actual GDB. The current production adapter sets its mask byte to zero, so nonzero masks are tested in the native harness.

## Correctness gate on small6

On job 62614166 the 48 kb fixture produced 24 full PAF lines at f=10 under each kernel, at one and two ranks. Both matched the independently generated fixed reference (SHA-256 `e7fdfaa70b2f92ef41ebca17133044fc3188acc5fbfaa25a27d88bf08848b507`). The directed relation contained 13,930 seeds across 52 tasks.

## Matched measurements

One run per cell on the same placement within each pair. Build, count and fill are maximum rank seconds for each phase. Kernel is the largest same-rank sum. Wall includes srun startup, alignment and conversion. Factor capacity is the maximum per rank. RSS is the maximum rank VmHWM. Node usage is the maximum sampled MemTotal minus MemAvailable, including the OS. See the benchmark README for conversion factors and raw logs.

| Dataset | f | Nodes × ranks/node | Kernel | Build s | Count s | Fill s | Kernel s | Wall s | Factor MiB | RSS GiB | Node GiB |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| small6 | 10 | 1 × 1 | fastga | 0.00000 | 0.00937 | 0.00758 | 0.01695 | 62.86 | 0.00 | 0.143 | 23.75 |
| small6 | 10 | 1 × 1 | spgemm | 0.00032 | 0.00025 | 0.00028 | 0.00085 | 71.99 | 0.12 | 0.140 | 23.75 |
| small6 | 10 | 1 × 2 | fastga | 0.00000 | 0.02867 | 0.00762 | 0.03630 | 50.84 | 0.00 | 0.145 | 23.84 |
| small6 | 10 | 1 × 2 | spgemm | 0.00040 | 0.00015 | 0.00025 | 0.00073 | 64.09 | 0.06 | 0.139 | 23.94 |
| small6 | 50 | 1 × 2 | fastga | 0.00000 | 0.02774 | 0.00760 | 0.03533 | 74.13 | 0.00 | 0.142 | 25.37 |
| small6 | 50 | 1 × 2 | spgemm | 0.00038 | 0.00015 | 0.00018 | 0.00070 | 109.74 | 0.06 | 0.142 | 25.37 |
| small6 | 100 | 1 × 2 | fastga | 0.00000 | 0.00807 | 0.00805 | 0.01612 | 102.06 | 0.00 | 0.144 | 25.27 |
| small6 | 100 | 1 × 2 | spgemm | 0.00022 | 0.00015 | 0.00018 | 0.00055 | 101.88 | 0.06 | 0.143 | 25.27 |
| yeast7 | 10 | 1 × 8 | fastga | 0.000 | 0.572 | 1.371 | 1.940 | 249.70 | 0.00 | 0.910 | 26.61 |
| yeast7 | 10 | 1 × 8 | spgemm | 0.048 | 0.249 | 0.949 | 1.241 | 238.25 | 37.98 | 0.890 | 27.08 |
| scerevisiae8 | 10 | 1 × 8 | fastga | 0.000 | 0.777 | 1.960 | 2.731 | 222.32 | 0.00 | 1.379 | 28.61 |
| scerevisiae8 | 10 | 1 × 8 | spgemm | 0.050 | 0.293 | 1.342 | 1.684 | 211.58 | 38.85 | 1.631 | 28.90 |

| Dataset | f | MPI ranks | Job | Directed seeds | Active tasks | Sorted PAF SHA-256 (first 16 hex digits) |
|---|---:|---:|---:|---:|---:|---|
| small6 | 10 | 1 | 62614166 | 13,930 | 52 | `e7fdfaa70b2f92ef` |
| small6 | 10 | 2 | 62614166 | 13,930 | 52 | `e7fdfaa70b2f92ef` |
| small6 | 50 | 2 | 62615187 | 13,930 | 52 | `e7fdfaa70b2f92ef` |
| small6 | 100 | 2 | 62615187 | 13,930 | 52 | `e7fdfaa70b2f92ef` |
| yeast7 | 10 | 8 | 62615188 | 307,637,546 | 28155 | `2dfb76b8f941a50f` |
| scerevisiae8 | 10 | 8 | 62615188 | 409,651,016 | 37903 | `f0eb610ce8b742c5` |

## Memory attribution

At f=10, yeast7's common adapter used up to 227.79 MiB per rank including the 128 MiB prefix index. The largest fetched item was 9.48 MiB, and the producer window held 9 bytes per local directed seed. Both kernels reached their highest rank RSS during alignment. The maximum recorded merge-stage RSS increased from 0.567 to 0.609 GiB with the sparse factors. The sampled node peak increased by 0.48 GiB. On scerevisiae8 the sparse factors added up to 38.85 MiB per rank, and the maximum rank RSS rose from 1.379 to 1.631 GiB. Dynamic work claims vary between runs, so attributing the entire RSS delta to factors would exceed the evidence.

## Human chr6 decision

The previous human extraction counted 11,439,544,067 occurrences. At f=100 a 13-byte native seed and a maximum of 98 directed partners per anchor give a loose 14.57 TB aggregate producer-window ceiling. The shared genome and its reverse complement consume 28.88 GiB per node. Worker items, halo fetches, strand buffers, sort space and raw giant results add rank-local peaks. The capped band-cost target provides no upper bound on item bytes. The explicit factors add storage during count and fill and do not reduce the size or lifetime of the producer window. Historical four-node f=10 RSS belongs to a different implementation. Neither that observation nor the ceiling establishes a safe 16-node placement for f=100. A 32-node run also needs an estimate of actual output and skew before allocating it.

[Source-level memory model and historical input provenance](sparse_matrix/evidence.md) · [Build, submission and metrics](../../jobs/spgemm/README.md)
