#!/usr/bin/env bash
# Requires Pandoc and pdfLaTeX with the packages imported by paper.tex.
set -euo pipefail
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d "$root/.typeset.XXXXXXXX")"
trap 'rm -rf -- "$work"' EXIT
cd "$work"
for name in B5 B6 P3 P3-moments N8; do
    pandoc --from=markdown+tex_math_dollars-raw_tex --to=latex -V block="$name" \
        --template="$root/typeset/paper.tex" -o "$name.tex" "$root/$name/proof.md"
    for pass in 1 2; do
        pdflatex -halt-on-error -interaction=nonstopmode "$name.tex" > "$name-build.txt" ||
            { tail -30 "$name-build.txt"; exit 1; }
    done
    grep -E 'Overfull|Warning|Output written' "$name-build.txt" || true
    cp "$name.pdf" "$root/$name/proof.pdf"
done
