#!/usr/bin/env bash
# Build the follow-up manuscripts from their Markdown components.
set -euo pipefail
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d "$root/.typeset.XXXXXXXX")"
trap 'rm -rf -- "$work"' EXIT
cd "$work"
sed 's/29 DEC 2026/30 DEC 2026/' "$root/typeset/paper.tex" > paper.tex
for block in "${@:-B6-surface B6-window P3-hierarchy}"; do
    for name in $block; do
        case "$name" in
            B6-surface) sections=(overview interpolation entropy detection likelihood endpoint response pairs multiples bubble arm strict initial optimal diagonal improved) ;;
            B6-window) sections=(overview proof consequences experiment spin pointwise exterior mixing) ;;
            P3-hierarchy) sections=(proof) ;;
            *) echo "Unknown manuscript $name" >&2; exit 2 ;;
        esac
        for section in "${sections[@]}"; do
            if [[ "$section" != "${sections[0]}" ]]; then printf '\n\n\\newpage\n\n'; fi
            sed -E 's/\[([^]]+)\]\([a-z-]+\.md\)/\1/g' "$root/$name/$section.md"
            printf '\n\n'
        done > manuscript.md
        "${PANDOC:-pandoc}" --from=markdown+tex_math_dollars+raw_tex --to=latex -V block="$name" \
            --template=paper.tex -o "$name.tex" manuscript.md
        for pass in 1 2; do
            pdflatex -halt-on-error -interaction=nonstopmode "$name.tex" > "$name-build.txt" ||
                { tail -32 "$name-build.txt"; exit 1; }
        done
        grep -E 'Overfull|Warning|Output written' "$name-build.txt" || true
        cp "$name.pdf" "$root/$name/proof.pdf"
    done
done
