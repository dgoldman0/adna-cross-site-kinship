"""Exploratory Eleuthera comparison and checks for low within-person variation."""
from archive import A, B, C, FOCAL, mismatch, prepare, write
from pathlib import Path
import argparse
import numpy as np


def windows(p):
    yield 'target', 7, 122.73, np.flatnonzero(p.target)
    for c in range(1, 23):
        if c == 7:
            continue
        ix = np.flatnonzero(p.chrom == c)
        cm = p.cm[ix]
        for k in range(int(np.ceil(cm.min()/12)), int(np.floor(cm.max()/12))):
            yield 'other', c, k*12, ix[(cm >= k*12) & (cm < k*12+12)]


def compare(p, valid, values, blocks, **info):
    rows = []
    for name, c, lo, positions in blocks:
        use = positions[valid[positions]]
        for mode, ix, minimum in (('all', use, 100), ('tv', use[p.tv[use]], 15)):
            row = dict(**info, window=name, chrom=c, start_cm=f'{lo:.2f}', markers=mode,
                       sites=len(ix), eligible=int(len(ix) >= minimum))
            for key, data in values.items():
                row[key] = f'{data[ix].mean():.8f}' if len(ix) else 'NA'
            rows.append(row)
    return rows


def eleuthera(p, out):
    rows, blocks = [], list(windows(p))
    for a, b in FOCAL:
        for anchor, partner in ((a, b), (b, a)):
            x, y, z = [p.g[k] for k in (anchor, partner, 'PC537')]
            valid = p.islands & (x < 3) & (y < 3) & (z < 3)
            d, e = mismatch(x, y), mismatch(x, z)
            rows.extend(compare(p, valid, dict(partner_diff=d, pc537_diff=e, advantage=d-e), blocks,
                                anchor=anchor, partner=partner))
    write(out/'eleuthera.tsv', rows)


def within(p, calls, out):
    rows, blocks = [], list(windows(p))
    for person in (A, B, C):
        counts, observed = calls[person]
        a, b = counts.astype(float)
        n = a+b
        diff = 2*a*b/np.maximum(1, n*(n-1))
        for ref, (mask, _) in p.refs.items():
            rows.extend(compare(p, observed & (n >= 2) & mask, dict(mismatch=diff), blocks,
                                person=person, ref=ref))
    write(out/'within.tsv', rows)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    for arg in ('folder', 'panels', 'out'):
        cli.add_argument(arg, type=Path)
    args = cli.parse_args()
    panel = prepare(args.folder, args.panels, args.out)
    eleuthera(panel, args.out)
