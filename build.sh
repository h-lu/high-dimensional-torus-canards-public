#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export SOURCE_DATE_EPOCH=1798070400 TZ=UTC
mkdir -p build/single build/modular
cp paper.tex build/single/canard-closure.tex
cp paper/*.tex build/modular/
for pair in single:canard-closure.tex modular:main.tex; do
 d="${pair%:*}"; f="${pair#*:}"
 (cd "build/$d"; for i in 1 2 3 4; do pdflatex -interaction=nonstopmode -halt-on-error -file-line-error -no-shell-escape -jobname=canard-closure "$f" > "pass-$i.log"; done)
done
cmp build/single/canard-closure.pdf build/modular/canard-closure.pdf
cmp paper.pdf build/single/canard-closure.pdf
echo "Both builds match the published PDF."
