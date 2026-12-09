"""Create a separate native QuPath project from verified dispositions and the v33 hierarchies."""

import argparse
import json
import os
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def build(source, output):
    source = source.resolve(strict=True)
    output = output.resolve(strict=True)
    dest = output / 'qupath'
    if source == dest:
        raise ValueError('Source and destination must be separate projects')
    raw = json.loads((source / 'project.qpproj').read_text())
    receipt = output / 'native_verification'
    receipt.mkdir(exist_ok=True)
    dest.mkdir(exist_ok=True)
    for name in ['classifiers', 'resources']:
        shutil.copytree(source / name, dest / name, dirs_exist_ok=True)
    raw['uri'] = (dest / 'project.qpproj').as_uri()
    (dest / 'project.qpproj').write_text(json.dumps(raw, indent=2) + '\n')
    catalog = dest / 'classifiers/classes.json'
    classes = json.loads(catalog.read_text())
    classes['pathClasses'] = [
        v
        for v in classes['pathClasses']
        if v['name'] not in ('Conflicting markers - excluded', 'Unresolved identity')
    ]
    classes['pathClasses'].append(
        {'name': 'Unresolved identity', 'color': 0xFFC58C39 - 2**32}
    )
    catalog.write_text(json.dumps(classes, indent=2) + '\n')
    for e in raw['images']:
        folder = Path('data') / str(e['entryID'])
        (dest / folder).mkdir(parents=True, exist_ok=True)
        for name in ['server.json', 'thumbnail.jpg']:
            if (source / folder / name).exists():
                shutil.copyfile(source / folder / name, dest / folder / name)

    def update(e):
        tag = e['imageName']
        command = [
            str(Path.home() / 'QuPath/bin/QuPath'),
            'script',
            '-a',
            str(source / 'project.qpproj'),
            '-a',
            str(dest / 'project.qpproj'),
            '-a',
            str(output),
            '-a',
            tag,
            str(Path(__file__).parent / 'qupath/apply_cell_eligibility.groovy'),
        ]
        with (receipt / (tag + '.log')).open('w') as stream:
            subprocess.run(
                command,
                stdout=stream,
                stderr=subprocess.STDOUT,
                check=True,
                env={
                    **os.environ,
                    'JAVA_TOOL_OPTIONS': '-Xmx12g -XX:ActiveProcessorCount=4',
                },
            )
        print(tag, flush=True)

    with ThreadPoolExecutor(4) as pool:
        list(pool.map(update, raw['images']))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        '--source', type=Path, default=Path('data/development/qupath-review-v33-native')
    )
    p.add_argument(
        '--out', type=Path, default=Path('data/development/cell-eligibility-20261202')
    )
    a = p.parse_args()
    build(a.source, a.out)
