"""Verify and align both packed archives against the public AADR release."""
import json
from pathlib import Path
import subprocess
import sys

import numpy as np

from tables import WORK, MERGED, check, digest, read, rows, save


def pack(g):
    g = np.pad(g, ((0, 0), (0, -g.shape[1] % 4)), constant_values=3)
    return (g[:, ::4] << 6) | (g[:, 1::4] << 4) | (g[:, 2::4] << 2) | g[:, 3::4]


def raw(matrix, indices):
    return (matrix[..., indices // 4] >> (6-2*(indices % 4)).astype('u1')) & 3


def inputs(prepared, matrix, pacific, cache):
    files = {}
    for r in rows("inputs"):
        base, name = r["input_id"].split("/", 1)
        if base == "prepared":
            p = prepared/name
        elif base == "cache":
            p = {matrix.name: matrix, pacific.name: pacific}.get(name, cache/name)
        elif base == "placement" and name.endswith((".py", ".cpp", "entries.tsv")):
            p = WORK / ("original.tsv" if name.endswith("entries.tsv") else name)
        else:
            continue
        check(digest(p) == r["sha256"], name)
        files[name] = p
    check(digest(WORK/"merged.jsonl") == MERGED, "panel")
    return files


def align(prepared, matrix, pacific, cache):
    files = inputs(prepared, matrix, pacific, cache)
    print("Input digests matched")
    people = rows("people")
    names = [r["person"] for r in people]
    pac = [i for i, r in enumerate(people) if r["family"]]
    west = [i for i in range(len(names)) if i not in pac]
    with np.load(matrix) as archive:
        ids = archive["genetic_id"].tolist()
        chrom, bp, tv, cm = (archive[k] for k in ("chrom","bp37","is_tv","cm"))
        packed = np.empty((len(names), (len(chrom)+3)//4), 'u1')
        packed[west] = archive["packed_mat"][[ids.index(names[i]) for i in west]]
    with np.load(prepared/"map.npz") as m:
        check(np.array_equal(cm, m["cm"]) and np.array_equal(tv, m["tv"]), "modern map")
    check(len(bp) == 1145078 and set(chrom) == set(range(1, 23)), "autosomes")
    key = chrom.astype('i8') * 10**9 + bp
    check(np.all(np.diff(key) > 0), "unique positions")
    print("Modern and historical coordinates checked")
    with np.load(pacific) as z:
        ids = z["genetic_id"].tolist()
        pg = z["packed_mat"][[ids.index(names[i]) for i in pac]]
        snp = files["v66.p1_2M_compatibility.aadr.patch.PUB.snp"]
        check(str(z["snp_sha256"]) == digest(snp), "Pacific SNP ordering")
    n = 4*pg.shape[1]
    coord, trans = np.zeros(n, 'i8'), np.zeros(n, bool)
    with snp.open() as f:
        for i, line in enumerate(f):
            _, c, _, pos, a, b = line.split()
            coord[i] = int(c)*10**9 + int(float(pos))
            trans[i] = a+b not in ("AG", "GA", "CT", "TC")
    n = i+1
    ix = np.searchsorted(coord[:n], key)
    check(np.all(np.diff(coord[:n]) >= 0) and np.array_equal(coord[ix], key), "coordinate join")
    check(np.all(np.searchsorted(coord[:n], key, side="right") == ix+1), "multiple alleles")
    check(np.array_equal(tv, trans[ix]), "transversion labels")
    packed[pac] = pack(raw(pg, ix))

    # Confirm both the allele orientation and the row/marker order against
    # raw source calls for every person with a direct AADR identifier.
    with files["v66.p1_2M_compatibility.aadr.patch.PUB.ind"].open() as f:
        ids = [r.split()[0] for r in f]
    selected = {ids.index(x): i for i, x in enumerate(names) if x in ids}
    check(set(pac) <= set(selected.values()) and len(selected) >= 490, "source identities")
    print("Checking", len(selected), "public rows")
    counts = np.zeros(len(names), dtype='i8')
    with subprocess.Popen(["zstdcat", str(files["2M.geno.zst"])], stdout=subprocess.PIPE,
                          bufsize=4 << 20) as p:
        header = p.stdout.read(48).split(b"\0")[0].split()
        check(header[0] == b"TGENO" and list(map(int, header[1:3])) == [len(ids), n], "TGENO")
        for j in range(len(ids)):
            buf = p.stdout.read((n+3)//4)
            check(len(buf) == (n+3)//4, "short row")
            if j in selected:
                i = selected[j]
                calls = raw(np.frombuffer(buf, 'u1'), ix)
                check(np.array_equal(calls, raw(packed[i], np.arange(len(ix)))), names[i])
                counts[i] = (calls != 3).sum()
        check(not p.stdout.read(1) and p.wait() == 0, "source read")
    save("alignment", [dict(panel=k, people=len(indices), markers=len(ix),
                             source_rows=int(np.count_nonzero(counts[indices])),
                             exact_nonmissing=int(counts[indices].sum()),
                             other=",".join(names[i] for i in indices if not counts[i]) or "none")
                       for k, indices in [("other", west), ("pacific", pac)]])

    # The Pacific network and the frozen modern windows use different maps.
    # Interpolate both ends on the frozen map and keep the physical bounds.
    maps = {k: (bp[chrom == k], cm[chrom == k]) for k in range(1, 23)}
    spans = []
    for r in map(json.loads, (WORK/"merged.jsonl").read_text().splitlines()):
        if r["kind"] != "link":
            continue
        c, x, y, left, right = r["span"]
        if r["network"] == "pacific":
            l, h = np.interp([x, y], *maps[c])
            left, right = f"{l:.8f}", f"{h:.8f}"
        spans.append(dict(a=r["a"], b=r["b"], ref=r["ref"], chrom=c, start_bp=x, end_bp=y,
                          start_cm=left, end_cm=right))
    save("spans", spans)
    np.save(WORK/"calls.npy", packed)
    print("Alignment complete", len(spans), "segments", counts.sum(), "nonmissing calls")


if __name__ == "__main__":
    align(*(Path(x) for x in sys.argv[1:]))
