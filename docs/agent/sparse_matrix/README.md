# Adaptive seed / sparse-matrix research package

Read [the five-page PDF](../sparse-matrix-foundations.pdf) or edit its
[Markdown source](../sparse-matrix-foundations.md). This is a research-only PR
against `main` at `f3423551b5d222072a102f5cacad583e0a33e74a`.
No production sources, input data, experimental results or fixtures are changed.
The small update to `../state.md` is the repository-required handoff.

## Reproduce semantic tests

Use **Python 3.10 or newer**. Perlmutter's `/usr/bin/python3` can be 3.6;
`/opt/cray/pe/python/3.11.7/bin/python3` worked for this research session.
The prototype and tests require no installed packages, MPI or allocation.
Run from the repository root:

```bash
python3 -m unittest discover -s docs/agent/sparse_matrix -p 'test_*.py' -v
python3 docs/agent/sparse_matrix/prototype.py
python3 docs/agent/sparse_matrix/c_oracle.py
```

The current audit includes Saksham's count/fill merge, cost-based dynamic RMA
queue, giant band-window splitting and node-shared genome at main `f342355`.
The PR remains closed, as requested.

The native oracle needs a C compiler with AddressSanitizer and UBSan; the
default is `gcc`, override with `--cc /path/to/compiler`. It extracts and compiles
the actual `new_self_merge_thread` body from this checkout, with test-only
stream/output shims. Generated C and executables are removed automatically.
For the new body it runs counting and fill separately, validates the dense
per-task counts and every final cursor, and compares the new orientation-flagged
wire records. It **does not build or modify** `pga-mpi-merge`. Source-body extraction is limited
to the current unindented closing-brace convention; source changes can require
updating the harness. The harness is single-threaded, single destination, and
uses the synthetic 4-position-byte / 2-contig-byte wire layout.

For the independent upstream comparison, fetch the **pinned source**, not HEAD:

```bash
curl --fail --location \
  https://raw.githubusercontent.com/thegenemyers/FASTGA/178afcbba2f79abc1686e3bd2b8a916969467e83/FastGA.c \
  --output /tmp/FastGA-178afcb.c
python3 docs/agent/sparse_matrix/c_oracle.py --upstream /tmp/FastGA-178afcb.c
```

The script refuses an upstream file with a different SHA-256. It copies the
merge body without rewriting its selection, cutoff, mask, strand or output
logic. The shim supplies types, sorted stream advancement, cumulative endpoint,
payload widths, buffer capacity, and temporary-file output. It deliberately
replaces the true adapter and MPI routing, so its evidence stops at seed records.
No upstream source or compiled executable is vendored by this PR.

Optional historical control (the previous audit baseline):

```bash
curl --fail --location \
  https://raw.githubusercontent.com/SakshamDiwan/DistributedPanGA/5c1be759aba59b8bb2da3318f41ece8f265569f1/src/fastga_pipeline.c \
  --output /tmp/pga-legacy-pipeline.c
python3 docs/agent/sparse_matrix/c_oracle.py --pipeline /tmp/pga-legacy-pipeline.c
```

The harness detects count/fill output versus legacy output from the extracted
body. Current task records set bit 7 of the length byte for opposite strands;
legacy controls retain the separate N/C stream encoding. The occurrence
relation and record multiplicities are compared under each format.

**Executed for the f342355 update:** 12/12 unittest methods pass; 300 deterministic random
inputs x two mask modes pass against an all-pairs reference, with three row-block
sizes each. Current main, legacy main `5c1be75`, and upstream each pass
**678 cases / 22,752 raw emitted records**,
with clean ASan/UBSan runs. Named native cases include f=0,1,2,3,4,10,100; groups
exactly at/below f; empty/singleton input; duplicate words and payloads; multiple
12-base groups; LCP 11,12,13,39,40; masks; all strand combinations; and coordinate
0 and 2^32-1. Tests compare multisets rather than sets or the verbose `nhits/2`.

The mathematical all-pairs Python reference is separate from the adjacent-LCP
implementation but is **not** treated as an independent FastGA oracle. Neither
these tests nor the native shim establish full end-to-end equivalence.

## Regenerate and check the PDF

The repository's paper template uses TeX Live, but no TeX commands were on PATH
in this session. The report uses a small ReportLab renderer and PyMuPDF for page
and text-bound checks/PNG previews. These are isolated report dependencies;
they are not needed by the semantic prototype. No system packages are changed.

```bash
python3 -m venv /tmp/pga-report-env
/tmp/pga-report-env/bin/pip install -r docs/agent/sparse_matrix/requirements-report.txt
/tmp/pga-report-env/bin/python docs/agent/sparse_matrix/render_report.py \
  --preview /tmp/pga-sparse-preview
```

Output: `docs/agent/sparse-matrix-foundations.pdf`. The renderer rejects anything
other than five pages and checks text coordinates for page overflow. Open all
five preview PNGs to inspect figures, table wrapping, contrast and clipping.
The diagrams are vector PDF drawing instructions, with no external images.
Liberation Sans/Mono fonts are used if available in `/usr/share/fonts/truetype`;
ReportLab's bundled Vera fonts provide a portable fallback. Different fonts
can change pagination; failures require reviewing the editable source/layout.

**Executed after the load-balancing update:** final PDF has exactly five Letter pages, all five rendered and
visually inspected. No clipped text/figures or overlapping rows were observed.
Only the requested final PDF is tracked; preview PNGs, bytecode, logs and native
executables remain temporary. This report's PDF is an explicit deliverable
exception to the generic ban on generated data/binaries.

## Reproduce historical memory re-analysis

```bash
python3 docs/agent/sparse_matrix/memory_audit.py \
  /global/u2/h/hsc53/pga-report-results-order
```

This reads six existing human logs without modifying them or launching jobs.
Provenance and hashes are in [evidence.md](evidence.md). The source logs are
user-local and are **not included** in this PR. A clone without these logs can
still run all prototype/native tests and regenerate the PDF. The recorded
historical results are f=10, four nodes, 32/64 ranks; no f=100, 32-node or 16-node
measurement was performed or inferred from them.

## Evidence and literature

The PDF citation keys [C1-C10] resolve to commit-pinned source links in
[evidence.md](evidence.md), with source-inspected and executed evidence separated.
[1] [Myers, Durbin & Zhou, FastGA (2025)](https://doi.org/10.1093/bioadv/vbaf238).
[2] [Guidi et al., diBELLA 2D](https://arxiv.org/abs/2010.10055), Section IV.D.
The latter is a precedent for a custom-semiring overlap product, not evidence
that its capped position lists preserve every FastGA adaptive seed.

`DistributedPanGA-1.pdf` was not available in inspected local paths or the
previous Drive title search. The load-balancing implementation is now available
on main `f342355` and was audited directly. Some bundled paper/agent notes
still describe static assignment; the report uses executable code instead.

Main now supports `PGA_FREQ=100`, uses whole 8/12-base prefix units, and has no
active int8 pair-owner rank cap. It holds all locally produced seeds in MPI
windows until collective release, fetches cost-based items dynamically, shares
an unpacked genome/RC per node, and reunites giant-window raw results for cleanup.
`PGA_SHARED_RC=0` halves the shared genome allocation.

The stale-bepos endpoint fix changes the alignment reference relative to old
main: new end-to-end tests must use correspondingly bug-fixed FastGA. Seed
count/fill tests do not validate queue progress, window halos, cleanup or PAFs.
No new Slurm jobs or production alignment runs were performed. Six historical
f=10 logs are contextual evidence only; no matched current f=100 baseline was
available for a 16-node feasibility claim.
