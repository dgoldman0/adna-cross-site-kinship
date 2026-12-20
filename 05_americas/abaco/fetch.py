"""Verify the ENA run list and fetch the seven indexed public capture alignments."""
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


def runs():
    if sha256(RUNS.read_bytes()).hexdigest() != EXPECTED:
        raise ValueError("Recheck ENA metadata")
    with RUNS.open() as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    for r in rows:
        if r['project'] != 'PRJEB38555' or url(r['run'], r['file']) != r['url']:
            raise ValueError("Wrong project or location")
    return rows


if __name__ == '__main__':
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument('cache', type=Path)
    download(args.parse_args().cache, [(r['run'], r['file'], int(r['bytes']), r['md5']) for r in runs()])
