# report

Paper draft, imported from the Overleaf starter project (Springer Nature `sn-jnl` template, Bioinformatics section layout).

- `main.tex`: preamble, authors, abstract, back matter; pulls in each section with `\input`
- `ref.bib`: references
- `sec/`: one file per section (introduction, methods, algorithm, implementation, discussion), so edits to different sections don't conflict
- `sn-jnl.cls`, `sn-nature.bst`: template files, don't edit

## build

On Perlmutter:

```
module load texlive/2024
cd report && latexmk -pdf main.tex
```

Locally: any TeX Live with `latexmk`. Clean up with `latexmk -C`.

Build outputs (including `main.pdf`) are gitignored, so pull and build rather than committing PDFs.

## Giglio working manuscript

The report branch keeps the original class and author metadata. See
evaluation/manuscript-checklist.md for the experiment-to-figure map and
remaining certification gates. To render locally while preserving the
archived main.pdf, build from report/ with TeX Live 2024 and latexmk:

    mkdir -p /tmp/giglio-report-build
    latexmk -pdf -outdir=/tmp/giglio-report-build main.tex
    cp /tmp/giglio-report-build/main.pdf giglio-draft.pdf

The main results use the frozen evaluation inventory. The appendix labels
the timing and correctness boundaries of the earlier figures. Update the
pending sections after the exact human comparisons have passed.
