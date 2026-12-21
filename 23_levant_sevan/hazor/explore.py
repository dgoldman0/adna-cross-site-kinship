"""Search jointly observed Y positions before consulting their branch annotations."""

import csv
from collections import defaultdict
from itertools import combinations
from panel import (
    FOCAL,
    PEOPLE,
    L,
    R,
    OUT,
    context,
    conversion,
    duplications,
    lift,
    read,
    require,
    sequence,
    write,
    ybrowse,
)
from measure import cli, recount, stream
from specimens import usable, bases

ALLELES = "ACGT"
BITS = {base: 1 << i for i, base in enumerate(ALLELES)}


def observe(args, k):
    import numpy as np

    data = bytearray(R - L + 1)
    region = range(L - 1, R)
    for r in stream(args, k):
        if not usable(r):
            continue
        for x, base, _ in bases(r, region):
            data[x - (L - 1)] |= BITS[base]
    return np.frombuffer(data, dtype=np.uint8)


def discovery(args, seq):
    import numpy as np

    matrix = {}
    for k in PEOPLE[::-1] if args.reverse else PEOPLE:
        matrix[k] = observe(args, k)
        print("Read", k, flush=True)
    valid = np.zeros(16, dtype=np.uint8)
    for b in BITS.values():
        valid[b] = b
    nucleotides = np.zeros(256, dtype=np.uint8)
    for k, v in BITS.items():
        nucleotides[ord(k)] = v
    groups = list(combinations(FOCAL, 2)) + [FOCAL]
    counts = {g: defaultdict(int) for g in groups}
    hits = set()
    for lo in range(0, R - L + 1, 1000000):
        hi = min(lo + 1000000, R - L + 1)
        a = {k: valid[v[lo:hi]] for k, v in matrix.items()}
        ref = nucleotides[np.frombuffer(seq[L - 1 + lo : L - 1 + hi].upper(), dtype=np.uint8)]
        comp = np.bitwise_or.reduce([a[k] for k in PEOPLE[3:]])
        for group in groups:
            x = a[group[0]]
            seen = x != 0
            agree = seen.copy()
            for k in group[1:]:
                seen &= a[k] != 0
                agree &= a[k] == x
            nonref = (ref != 0) & (ref != x)
            alternative = (comp & ~x) != 0
            keep = agree & (nonref | alternative)
            for label, mask in (
                ("joint", seen),
                ("concordant", agree),
                ("discordant", seen & ~agree),
                ("differ_reference", agree & nonref),
                ("contrast", agree & alternative),
                ("retained", keep),
            ):
                counts[group][label] += int(mask.sum())
            hits.update((lo + L + np.flatnonzero(keep)).tolist())
    census = [dict(people=",".join(g), **counts[g]) for g in groups]
    write(args.out, "opportunities", census)
    print("Selected", len(hits), "positions", flush=True)
    return hits, matrix


def annotations(args, hits, seq):
    down, up = conversion(args.refs)
    dups = duplications(args.refs)
    known = {int(r["pos"]) for r in read(OUT / "panel.tsv")}
    notes = defaultdict(set)
    branches = defaultdict(set)
    with (args.yleaf / "markers.txt").open() as f:
        for c, name, branch, p, _, a, b in csv.reader(f, delimiter="\t"):
            if c.lower() == "chry" and p.isdigit() and int(p) in hits:
                notes[int(p)].add((name, a, b, "Yleaf"))
                branches[int(p)].add(branch)
    to38 = {p: lift(up, p) for p in hits}
    to19 = {v: p for p, v in to38.items() if v is not None and lift(down, v) == p}
    for y, names, a, b in ybrowse(args.refs, to19):
        for n in names.split(","):
            notes[to19[y]].add((n, a, b, "YBrowse"))
    for p in sorted(hits):
        v = notes[p]
        c = context(seq, dups, p)
        pairs = {(a, b) for _, a, b, _ in v}
        aa = da = ".."
        if len(pairs) == 1:
            a, b = next(iter(pairs))
            if {a, b} <= set(ALLELES) and a != b and c["reference"] in (a, b):
                aa, da = a, b
        yield dict(
            pos=p,
            pos38=to38[p] if to19.get(to38[p]) == p else "..",
            **c,
            in_panel=int(p in known),
            yleaf=",".join(sorted(branches[p])) or "..",
            names=",".join(sorted({r[0] for r in v})) or "..",
            sources=",".join(sorted({r[-1] for r in v})) or "..",
            aa=aa,
            da=da,
        )


def scan(args, *, frozen=False):
    seq = sequence(args.refs)
    hits, matrix = discovery(args, seq)
    rows = []
    for k in PEOPLE[::-1] if args.reverse else PEOPLE:
        for r in recount(args, k, hits):
            mask = sum(v for b, v in BITS.items() if r[b])
            prior = matrix[k][r["pos"] - L]
            if r["disagree"]:
                require(int(prior).bit_count() > 1, k)
            else:
                require(prior == mask, (r["pos"], k))
            if r["fragments"]:
                rows.append(r)
    write(args.out, "candidate_bases", sorted(rows, key=lambda r: (r["pos"], r["person"])))
    if frozen:
        require(
            hits == {int(r["pos"]) for r in read(OUT / "annotations.tsv")}, "Candidate positions"
        )
    else:
        write(args.out, "annotations", annotations(args, hits, seq))


if __name__ == "__main__":
    scan(cli(__doc__))
