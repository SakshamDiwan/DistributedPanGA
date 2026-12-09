#!/bin/bash
# Build the annotated review PDF and the clean manuscript PDF from this directory.
# Annotated: review boxes and roadmap shown (main.tex as committed).
# Clean: \commentsfalse and \roadmapfalse, in a temporary copy; main.tex is not changed.
# Usage: bash build-pdfs.sh   (on Perlmutter: module load texlive/2024 first)
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
build() {
  (cd "$1" && pdflatex -interaction=nonstopmode main.tex >/dev/null && bibtex main >/dev/null \
     && pdflatex -interaction=nonstopmode main.tex >/dev/null && pdflatex -interaction=nonstopmode main.tex >/dev/null)
  if grep -q '^!' "$1/main.log" || grep -q 'undefined' "$1/main.log"; then
    echo "build failed or has undefined references: $1/main.log" >&2; exit 1
  fi
}
cp -r "$here" "$work/annotated"; cp -r "$here" "$work/clean"
sed -i 's/^\\newif\\ifcomments \\commentstrue/\\newif\\ifcomments \\commentsfalse/;
        s/^\\newif\\ifroadmap \\roadmaptrue/\\newif\\ifroadmap \\roadmapfalse/' "$work/clean/main.tex"
grep -q '^\\newif\\ifcomments \\commentsfalse' "$work/clean/main.tex"
grep -q '^\\newif\\ifroadmap \\roadmapfalse' "$work/clean/main.tex"
build "$work/annotated"; build "$work/clean"
cp "$work/annotated/main.pdf" "$here/giglio-sc27-draft.pdf"
cp "$work/clean/main.pdf" "$here/giglio-sc27-clean.pdf"
echo "commit $(git -C "$here" rev-parse --short HEAD)$(git -C "$here" diff --quiet -- . || echo ' (uncommitted changes)')"
pdflatex --version | head -1
sha256sum "$here/giglio-sc27-draft.pdf" "$here/giglio-sc27-clean.pdf"
