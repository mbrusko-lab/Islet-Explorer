"""Build the validation notebooks from their percent-format sources and optionally execute them.

    python build_notebooks.py                 # write notebooks/pubapp_validation/*.ipynb
    python build_notebooks.py --execute       # ... and run each one in place
    python build_notebooks.py --execute 02    # ... only those whose name starts with 02

Sources live in src/NN_name.py. A line `# %% [markdown]` starts a markdown cell whose lines
are written as `# text`; a line `# %%` starts a code cell.
Run with the pubapp-validation environment (environment.yml): pandas, pyarrow, anndata, geopandas, nbclient.
The release root is set in pubapp_common.py (PUBAPP_RELEASE_ROOT overrides it).
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import nbformat
from nbclient import NotebookClient

HERE = Path(__file__).resolve().parent
SRC = HERE / 'src'


def parse(path: Path) -> nbformat.NotebookNode:
    cells, kind, buf = [], None, []

    def flush():
        if kind is None:
            return
        text = '\n'.join(buf).strip('\n')
        if kind == 'markdown':
            lines = [ln[2:] if ln.startswith('# ') else ln.lstrip('#') for ln in text.splitlines()]
            cells.append(nbformat.v4.new_markdown_cell('\n'.join(lines)))
        elif text.strip():
            cells.append(nbformat.v4.new_code_cell(text))

    for line in path.read_text().splitlines():
        if line.startswith('# %% [markdown]'):
            flush(); kind, buf = 'markdown', []
        elif line.startswith('# %%'):
            flush(); kind, buf = 'code', []
        else:
            buf.append(line)
    flush()
    nb = nbformat.v4.new_notebook(cells=cells)
    nb.metadata['kernelspec'] = {'display_name': 'Python 3 (ipykernel)', 'language': 'python',
                                 'name': 'python3'}
    nb.metadata['language_info'] = {'name': 'python'}
    return nb


def main(argv):
    execute = '--execute' in argv
    prefixes = [a for a in argv if not a.startswith('--')]
    for src in sorted(SRC.glob('*.py')):
        if prefixes and not any(src.stem.startswith(p) for p in prefixes):
            continue
        nb = parse(src)
        out = HERE / f'{src.stem}.ipynb'
        if execute:
            t0 = time.time()
            client = NotebookClient(nb, timeout=3600, kernel_name='python3',
                                    resources={'metadata': {'path': str(HERE)}})
            try:
                client.execute()
                status = 'ok'
            except Exception as exc:  # keep the partial notebook so the failure is visible
                status = f'ERROR {type(exc).__name__}: {str(exc).splitlines()[0][:200] if str(exc) else ""}'
            print(f'{src.stem}: {status} ({time.time() - t0:.0f} s)', flush=True)
        nbformat.write(nb, out)
        print('wrote', out.name, flush=True)


if __name__ == '__main__':
    main(sys.argv[1:])
