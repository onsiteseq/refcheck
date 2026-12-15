#!/usr/bin/env bash
# Сборка PDF статей RefCheck: статья и дополнение, RU и EN.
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

# Вёрстка таблиц ломается молча: колонки наезжают друг на друга, оставаясь внутри полей,
# поэтому проверки полей недостаточно. Требуем отсутствия пропавших глифов, выхода за
# поля и перекрытия строк. Без PyMuPDF проверка пропускается с предупреждением.
check_layout() {
  python3 - "$@" <<'PY' || exit 1
import sys
try:
    import pymupdf
except ImportError:
    print('ВНИМАНИЕ: PyMuPDF не установлен, вёрстка PDF не проверена', file=sys.stderr)
    raise SystemExit(0)

problems = 0
for name in sys.argv[1:]:
    doc = pymupdf.open(name)
    glyphs = margin = overlap = 0
    report = []
    for i, page in enumerate(doc):
        w, h = page.rect.width, page.rect.height
        spans = [s for b in page.get_text('dict')['blocks']
                 for l in b.get('lines', []) for s in l['spans'] if s['text'].strip()]
        for s in spans:
            if '�' in s['text']:
                glyphs += 1
                report.append(f'  стр. {i + 1}: нет глифа в {s["text"][:40]!r}')
            x0, y0, x1, y1 = s['bbox']
            if x0 < 20 or x1 > w - 20 or y0 < 20 or y1 > h - 20:
                margin += 1
                report.append(f'  стр. {i + 1}: за полями {s["text"][:40]!r}')
        for a in range(len(spans)):
            for b in range(a + 1, len(spans)):
                x0a, y0a, x1a, y1a = spans[a]['bbox']
                x0b, y0b, x1b, y1b = spans[b]['bbox']
                if min(y1a, y1b) - max(y0a, y0b) <= 0.5 * min(y1a - y0a, y1b - y0b):
                    continue
                if min(x1a, x1b) - max(x0a, x0b) > 1.0:
                    overlap += 1
                    report.append(f'  стр. {i + 1}: наложение '
                                  f'{spans[a]["text"][:28]!r} / {spans[b]["text"][:28]!r}')
    total = glyphs + margin + overlap
    status = 'ок' if not total else 'ПРОБЛЕМЫ'
    print(f'Вёрстка {name}: {status} (глифов {glyphs}, за полями {margin}, наложений {overlap})')
    for line in report[:10]:
        print(line)
    problems += total
raise SystemExit(1 if problems else 0)
PY
}

python3 -I -B manuscript/figures/build_diagrams.py
python3 -I manuscript/check_numbers.py
pdf refcheck-article-ru.pdf ru-RU article-ru.md
pdf refcheck-article-en.pdf en-US article-en.md
pdf refcheck-supplement-ru.pdf ru-RU supplement-ru.md
pdf refcheck-supplement-en.pdf en-US supplement-en.md
check_layout "$root/manuscript/refcheck-article-ru.pdf" \
             "$root/manuscript/refcheck-article-en.pdf" \
             "$root/manuscript/refcheck-supplement-ru.pdf" \
             "$root/manuscript/refcheck-supplement-en.pdf"
