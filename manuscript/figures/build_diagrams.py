#!/usr/bin/env python3
"""Build monochrome RU/EN workflow figures from one local TikZ source."""
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main():
    env = dict(os.environ, SOURCE_DATE_EPOCH=os.environ.get('SOURCE_DATE_EPOCH', '1796342400'), FORCE_SOURCE_DATE='1')
    with tempfile.TemporaryDirectory(prefix='refcheck-figures-') as tmp:
        for lang in ('en', 'ru'):
            expression = (r'\def\RussianDiagram{1}' if lang == 'ru' else '') + r'\input{workflow.tex}'
            command = ['xelatex', '-halt-on-error', '-interaction=nonstopmode',
                       f'-jobname=workflow-{lang}', f'-output-directory={tmp}', expression]
            proc = subprocess.run(command, cwd=HERE, env=env, capture_output=True, text=True, timeout=90)
            if proc.returncode:
                raise RuntimeError(f'Diagram build failed ({lang}):\n{proc.stdout}\n{proc.stderr}')
            shutil.copyfile(Path(tmp) / f'workflow-{lang}.pdf', HERE / f'workflow-{lang}.pdf')
            print(f'Figure: {HERE / f"workflow-{lang}.pdf"}')


if __name__ == '__main__':
    main()
