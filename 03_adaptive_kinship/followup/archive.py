"""Read the public Study 28 calls and build a separate scratch panel per fit."""
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np

from adaptive_kinship.panels import digest, load_panel, read, write

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
STUDY = ROOT / "28_silk_road"
XJ = STUDY / "xinjiang" / "outputs"
PANELS = ("xinjiang", "hetian")
CLASSES = ("AG", "CT", "AC", "AT", "CG", "GT")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def roster(name):
    rows = read(STUDY/name/"outputs"/"people.tsv")
    if name == "hetian":
        rows = [p for p in rows if p["group"] in {"focal", "xinjiang"}]
    require(all(p["role"] == "PRIMARY" for p in rows), "Primary samples only")
    for key in ("master_id", "genetic_id"):
        require(len({p[key] for p in rows}) == len(rows), "Duplicate " + key)
    require(len({(p["locality"], p["skeletal_code"]) for p in rows}) == len(rows),
            "Repeated skeleton at the same locality")
    return rows


def extract(archive):
    """Check the public distribution and extract each distinct assay only once."""
    sys.path.insert(0, str(ROOT/"02_pacific"))
    from prepare import stream_aadr

    files = read(XJ/"inputs.tsv")[:4]
    for row in files:
        path = archive/row["input_id"]
        require(path.stat().st_size == int(row["size_bytes"]) and digest(path) == row["sha256"],
                "Archive mismatch " + path.name)
    _, ind, snp, geno = [archive/r["input_id"] for r in files]
    ids = [line.split()[0] for line in ind.read_text().splitlines()]
    samples = {}
    for name in PANELS:
        for p in roster(name):
            i = int(p["source_row"])
            require(p["genetic_id"] == ids[i], "Assay mismatch at " + str(i))
            samples[i] = dict(source_row=i, genetic_id=ids[i])
    with snp.open() as stream:
        count = sum(1 for _ in stream)
    raw = stream_aadr(geno, len(ids), count, list(samples.values()))
    print("Verified four public inputs and extracted", len(raw), "assays", flush=True)
    return raw, snp, files


def full_map(snp):
    """Build Study 28's unspaced unique autosomal map with substitution codes."""
    fields = []
    with snp.open() as stream:
        for index, line in enumerate(stream):
            _, chrom, m, bp, a, b = line.split()
            c, pos = int(chrom), int(float(bp))
            key = "".join(sorted((a, b)))
            if (not 1 <= c <= 22 or key not in CLASSES
                    or c == 6 and 25000000 <= pos <= 35000000
                    or c == 8 and 7000000 <= pos <= 13000000):
                continue
            fields.append((index, c, pos, float(m)*100, CLASSES.index(key)))
    arr = np.array(fields, dtype="i8,i4,i4,f8,i1")
    del fields
    arr = arr[np.lexsort((arr["f2"], arr["f1"]))]
    dup = (np.diff(arr["f1"]) == 0) & (np.diff(arr["f2"]) == 0)
    arr = arr[~(np.r_[dup, False] | np.r_[False, dup])]
    return SimpleNamespace(idx=arr["f0"].copy(), chrom=arr["f1"].copy(), bp=arr["f2"].copy(),
                           cm=arr["f3"].copy(), sub=arr["f4"].copy(), tv=arr["f4"] >= 2)


def single_calls(rows, raw, smap):
    lut = ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype(np.uint8)
    calls = {}
    for r in rows:
        g = lut[raw[r["genetic_id"]]].ravel()[smap.idx]
        if not (g == 1).any():
            calls[r["master_id"]] = np.where(g == 3, 2, g//2).astype(np.uint8)
    return calls


def public_panel(name, raw, snp, tmp):
    rows = roster(name)
    ids = [r["genetic_id"] for r in rows]
    write(tmp/"roster.tsv", rows)
    np.savez(tmp/"packed.npz", genetic_id=ids, packed_mat=np.stack([raw[g] for g in ids]),
             snp_sha256=digest(snp))
    return load_panel(tmp/"roster.tsv", tmp/"packed.npz", snp)


def observations(smap, sc, ids, refs):
    ones = sum((sc[x] == 1).astype(np.int16) for x in refs)
    zeros = sum((sc[x] == 0).astype(np.int16) for x in refs)
    cols = [sc[x] for x in ids]
    if len(ids) == 2:
        cols.append(np.full_like(cols[0], 2))
    return dict(chrom=smap.chrom, bp=smap.bp, cm=smap.cm, tv=smap.tv,
                ones=ones, zeros=zeros, calls=np.column_stack(cols))
