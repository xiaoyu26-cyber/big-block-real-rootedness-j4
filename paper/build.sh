#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
out=${1:-build}
mkdir -p "$out"
for pass in 1 2 3; do
  pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory="$out" main.tex
done
if grep -Eq 'undefined references|undefined citations|LaTeX Warning: (Reference|Citation).*undefined|Overfull .hbox|Missing character:' "$out/main.log"; then
  echo 'Check references, glyphs and line lengths in the final log.' >&2
  exit 1
fi
