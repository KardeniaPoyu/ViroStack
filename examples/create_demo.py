#!/usr/bin/env python3
"""Create independent illustrative projects outside the workflow checkout."""
import argparse
import gzip
import random
import shutil
import subprocess
import sys
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project', required=True, type=Path)
    args = parser.parse_args()
    root = args.project.expanduser().resolve()
    if root == REPO or REPO in root.parents:
        parser.error('project must be outside the workflow checkout')
    subprocess.run([sys.executable, str(REPO / 'scripts/pipeline.py'), 'init', '--project', str(root)], check=True)
    data = root / 'data'
    data.mkdir(exist_ok=True)
    # Deterministic distinct fragments; mate 2 is the reverse complement of
    # the fragment's opposite end. Use a fresh stream so reruns are identical.
    rng = random.Random(20261110)
    fragments = [''.join(rng.choices('ACGT', k=240)) for _ in range(4)]
    complement = str.maketrans('ACGT', 'TGCA')
    for mate in (1, 2):
        with (data / f'reads_{mate}.fq.gz').open('wb') as raw:
            with gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as output:
                for n, fragment in enumerate(fragments, 1):
                    seq = fragment[:120] if mate == 1 else fragment[-120:].translate(complement)[::-1]
                    output.write(f'@toy{n}/{mate}\n{seq}\n+\n{"I" * len(seq)}\n'.encode())
    (data / 'contigs.fna').write_text('>toy_contig\n' + 'ACGT' * 800 + '\n')
    (data / 'viral_catalog.fna').write_text('>toy_viral_sequence\n' + 'ACGT' * 800 + '\n')
    (root / 'samples.tsv').write_text('sample\tread1\tread2\tcontigs\tviral_candidates\n'
        'toy\tdata/reads_1.fq.gz\tdata/reads_2.fq.gz\tdata/contigs.fna\t\n')
    configs = root / 'configs'
    for name in ('catalog', 'annotation'):
        shutil.copytree(configs / 'default', configs / name)
    def config(name):
        path = configs / name / 'config.yaml'
        return path, yaml.safe_load(path.read_text())
    def save(path, obj):
        path.write_text(yaml.safe_dump(obj, sort_keys=False))
    path, qc = config('default')
    qc['run']['directory'] = 'runs/qc'
    qc['modules']['qc']['enabled'] = True
    save(path, qc)
    path, catalog = config('catalog')
    catalog['run']['directory'] = 'runs/catalog'
    for module in ('viral_detection', 'viral_quality', 'viral_catalog'):
        catalog['modules'][module]['enabled'] = True
    save(path, catalog)
    path = configs / 'catalog/modules/viral_detection.yaml'
    settings = yaml.safe_load(path.read_text())
    settings['tools']['virsorter2'] = True
    save(path, settings)
    path = configs / 'catalog/modules/viral_catalog.yaml'
    settings = yaml.safe_load(path.read_text())
    settings['anicalc_script'] = 'references/checkv/anicalc.py'
    settings['aniclust_script'] = 'references/checkv/aniclust.py'
    save(path, settings)
    save(configs / 'catalog/databases.yaml', {key: {'path': f'references/{key}'} for key in ('virsorter2', 'checkv')})
    path, annotation = config('annotation')
    annotation['run']['directory'] = 'runs/annotation'
    annotation['inputs']['viral_catalog'] = 'data/viral_catalog.fna'
    annotation['modules']['viral_annotation']['enabled'] = True
    save(path, annotation)
    path = configs / 'annotation/modules/viral_annotation.yaml'
    settings = yaml.safe_load(path.read_text())
    settings['tools']['genomad'] = True
    save(path, settings)
    save(configs / 'annotation/databases.yaml', {'genomad': {'path': 'references/genomad'}})
    print(f'Demo projects created under {root}. See examples/README.md for required resources.')


if __name__ == '__main__':
    main()
