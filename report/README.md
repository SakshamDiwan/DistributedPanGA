# report

SC27 paper draft (ACM `acmart`, `sigconf,review,anonymous`), mirrored from Overleaf.

- `overleaf/main.tex`: preamble, abstract, review-box macros and back matter; pulls in the sections with `\input`
- `overleaf/sec/`: one file per section (introduction, prior, methods, algorithm, implementation, results, discussion)
- `overleaf/roadmap.tex`: roadmap and open items, shown only in the annotated build
- `overleaf/ref.bib`: references
- `overleaf/sec/harshaan/`, `overleaf/sec/saksham/`, `overleaf/fig/`, `overleaf/sec/alignment.tex`: older drafts, not compiled
- `evaluation/`: experiment inventory (`trials.tsv`, `correctness.tsv`) behind the numbers in the paper

## build

On Perlmutter:

```
module load texlive/2024
cd report/overleaf && bash build-pdfs.sh
```

This writes `giglio-sc27-draft.pdf` (with review boxes and roadmap) and
`giglio-sc27-clean.pdf` (without), and fails on LaTeX errors or undefined
references. Both PDFs are committed so they can be read on GitHub.
