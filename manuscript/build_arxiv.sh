#!/usr/bin/env bash
# Build the arXiv submission package for the English article.
#
# arXiv rejects a PDF that was produced from TeX source, so the submission is
# LaTeX source. arXiv runs XeLaTeX (a processor option since November 2025) on
# TeX Live 2025, where fontspec cannot look a font up by name: fonts must be
# named by file. Hence DejaVuSerif.ttf rather than "DejaVu Serif".
#
# Output: manuscript/arxiv/{refcheck-arxiv.tex,figures/workflow-en.pdf} plus a
# locally compiled refcheck-arxiv.pdf, which is NOT part of the upload.
set -euo pipefail
cd "$(dirname "$0")"
out=arxiv
rm -rf "$out"
mkdir -p "$out/figures"

python3 - <<'PY'
from pathlib import Path
article = Path('article-en.md').read_text()
supplement = Path('supplement-en.md').read_text()
# Drop the supplement's own YAML header: its title must not override the article's.
assert supplement.startswith('---\n')
supplement = supplement.split('---\n', 2)[2].lstrip()
Path('arxiv/source.md').write_text(article.rstrip() + '\n\n\\clearpage\n\n' + supplement)
PY

pandoc arxiv/source.md -s -t latex -o "$out/refcheck-arxiv.tex" \
  --from=markdown+pipe_tables+gfm_auto_identifiers \
  --lua-filter=pdf-layout.lua \
  --metadata lang=en-US \
  -V papersize=a4 -V geometry:margin=23mm -V fontsize=11pt \
  -V mainfont='DejaVuSerif.ttf' \
  -V mainfontoptions='BoldFont=DejaVuSerif-Bold.ttf,ItalicFont=DejaVuSerif-Italic.ttf,BoldItalicFont=DejaVuSerif-BoldItalic.ttf' \
  -V sansfont='DejaVuSans.ttf' \
  -V sansfontoptions='BoldFont=DejaVuSans-Bold.ttf,ItalicFont=DejaVuSans-Oblique.ttf,BoldItalicFont=DejaVuSans-BoldOblique.ttf' \
  -V monofont='DejaVuSansMono.ttf' \
  -V monofontoptions='BoldFont=DejaVuSansMono-Bold.ttf,ItalicFont=DejaVuSansMono-Oblique.ttf,BoldItalicFont=DejaVuSansMono-BoldOblique.ttf' \
  -V colorlinks=true -V linkcolor=MidnightBlue -V urlcolor=MidnightBlue
rm arxiv/source.md

cp figures/workflow-en.pdf "$out/figures/"

# Compile exactly what will be uploaded, with the engine arXiv will use.
( cd "$out" && for pass in 1 2; do
    xelatex -interaction=nonstopmode -halt-on-error refcheck-arxiv.tex \
      >"xelatex-$pass.log" 2>&1 \
      || { echo "xelatex failed; see $PWD/xelatex-$pass.log" >&2; exit 1; }
  done )

python3 - "$out/refcheck-arxiv.pdf" <<'PY'
import pymupdf
import sys
with pymupdf.open(sys.argv[1]) as doc:
    bad = [(i + 1, line) for i, page in enumerate(doc)
           for line in page.get_text().splitlines() if '�' in line]
    over = []
    for i, page in enumerate(doc):
        for block in page.get_text('dict')['blocks']:
            for line in block.get('lines', []):
                for span in line['spans']:
                    if not span['text'].strip():
                        continue
                    # 5 pt of slack: justified prose in these documents
                    # already runs up to ~4 pt past the margin.
                    if span['bbox'][2] > page.rect.width - 65.2 + 5:
                        over.append((i + 1, span['text'].strip()[:60]))
    # A narrow table column prints its text on top of the next column while
    # staying inside the page margin, so the margin check above cannot see it.
    collide = []
    for i, page in enumerate(doc):
        spans = [span
                 for block in page.get_text('dict')['blocks']
                 for line in block.get('lines', [])
                 for span in line['spans'] if span['text'].strip()]
        for a in range(len(spans)):
            for b in range(a + 1, len(spans)):
                x0a, y0a, x1a, y1a = spans[a]['bbox']
                x0b, y0b, x1b, y1b = spans[b]['bbox']
                # Same text line only: ignore the usual vertical near-misses.
                if min(y1a, y1b) - max(y0a, y0b) <= 0.5 * min(y1a - y0a, y1b - y0b):
                    continue
                if min(x1a, x1b) - max(x0a, x0b) > 1.0:
                    collide.append((i + 1, spans[a]['text'].strip()[:40],
                                    spans[b]['text'].strip()[:40]))
    for page, line in bad:
        print(f'Page {page}: missing glyph: {line}')
    for page, text in over:
        print(f'Page {page}: outside the margin: {text}')
    for page, one, two in collide:
        print(f'Page {page}: overlapping text: {one!r} over {two!r}')
    print(f'{sys.argv[1]}: {len(doc)} pages; missing glyphs: {len(bad)}; '
          f'outside the margin: {len(over)}; overlapping: {len(collide)}')
    sys.exit(1 if bad or over or collide else 0)
PY

# Only these go to arXiv; the compiled PDF and logs stay behind.
( cd "$out" && rm -f ./*.log ./*.aux ./*.out ./*.toc \
    && tar czf ../refcheck-arxiv.tar.gz refcheck-arxiv.tex figures )
printf 'Upload: %s\n' "$(cd .. && pwd)/manuscript/refcheck-arxiv.tar.gz"
