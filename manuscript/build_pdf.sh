#!/usr/bin/env bash
# Сборка PDF статей RefCheck: по умолчанию новая статья (RU и EN), с --legacy — прежний черновик
# про правило единственного попадания (methods-results.md).
set -euo pipefail
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
cd "$root"
mkdir -p .lake
work=$(mktemp -d "$root/.lake/manuscript-pdf.XXXXXXXX")
export TMPDIR="$work"

pdf() {  # out.pdf lang source...
  local out=$1 lang=$2; shift 2
  local stamp
  stamp=$(git log -1 --format=%ct -- "${@/#/manuscript/}" 2>/dev/null || true)
  # Extracted archives have no .git; use the fixed manuscript date in that case.
  export SOURCE_DATE_EPOCH=${SOURCE_DATE_EPOCH:-${stamp:-1796342400}}
  export FORCE_SOURCE_DATE=1
  ( cd manuscript && pandoc "$@" \
      --from=markdown+pipe_tables+gfm_auto_identifiers --pdf-engine=xelatex --lua-filter=pdf-layout.lua \
      --metadata lang="$lang" \
      -V papersize=a4 -V geometry:margin=23mm -V fontsize=11pt \
      -V mainfont='DejaVu Serif' -V sansfont='DejaVu Sans' -V monofont='DejaVu Sans Mono' \
      -V colorlinks=true -V linkcolor=MidnightBlue -V urlcolor=MidnightBlue \
      --output="$work/$out" >"$work/pandoc-$out.log" 2>&1 ) \
    || { printf 'Pandoc failed; log: %s\n' "$work/pandoc-$out.log" >&2; exit 1; }
  install -m 0644 "$work/$out" "$root/manuscript/$out"
  printf 'PDF: %s\n' "$root/manuscript/$out"
}

if [[ ${1:-} == --legacy ]]; then
  python3 -I manuscript/build_tables.py --check
else
  python3 -I -B manuscript/figures/build_diagrams.py
  python3 -I manuscript/check_numbers.py
  pdf refcheck-article-ru.pdf ru-RU article-ru.md
  pdf refcheck-article-en.pdf en-US article-en.md
  pdf refcheck-supplement-ru.pdf ru-RU supplement-ru.md
  pdf refcheck-supplement-en.pdf en-US supplement-en.md
fi
