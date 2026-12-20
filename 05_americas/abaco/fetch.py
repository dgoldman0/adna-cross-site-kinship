"""Verify the ENA run list and fetch the indexed public alignments."""
import argparse
import csv
from hashlib import sha256
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / '02_pacific/adaptive'))
from epi_download import download, url

RUNS = HERE / 'outputs/runs.tsv'
EXPECTED = '2bd0ce5190ea6dcba902b8ed6831a3553a5e491067f2a1f8b04947a3225b10d5'
MT_RUNS = HERE / 'outputs/mt_runs.tsv'
MT_EXPECTED = '9d36c91d216376dd7bd5d204fd943a38385a1379150038dabf180ce1cbf02d54'


def runs(mitochondrial=False):
    path, expected = (MT_RUNS, MT_EXPECTED) if mitochondrial else (RUNS, EXPECTED)
    if sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError("Recheck ENA metadata")
    with path.open() as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    for r in rows:
        if r['project'] != 'PRJEB38555' or url(r['run'], r['file']) != r['url']:
            raise ValueError("Wrong project or location")
    return rows


if __name__ == '__main__':
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument('cache', type=Path)
    args.add_argument('--mt', action='store_true', help='Use the separate mitochondrial supplement')
    opt = args.parse_args()
    download(opt.cache, [(r['run'], r['file'], int(r['bytes']), r['md5']) for r in runs(opt.mt)])
