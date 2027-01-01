"""Recount the Chuiya control from the two saved pileups and the Study 65 marker map."""
import csv
import hashlib
from pathlib import Path
import sys

import numpy as np


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main(work, table):
    if digest(table) != "ba884a0cb9800031baf7f68821e0233763b05d57114321406e588648305de4da":
        raise ValueError("Changed source windows")
    with table.open() as f:
        windows = [r for r in csv.DictReader(f, delimiter="\t") if r["pair"] == "I20528 x I32545"]
    assert len(windows) == 8
    pileups = [work / "pileups" / (sid+".npz") for sid in ("I20528", "I32545")]
    grid = work / "raw_haproh_es.snp"
    pins = ("179b20bbae8d8eaa5a42df888b3aa03c19f161e043498172e627ed2e0e642a89",
            "c1831944c09c580eee41a1b3783569842d182b42aef5763ce64801a748126faf",
            "fc8d9a41c3631614b0dac3610fdafe46363b793bfb26cf319e0baf515e1c288d")
    for path, expected in zip(pileups + [grid], pins, strict=True):
        if digest(path) != expected:
            raise ValueError(f"Changed input {path.name}")
    chrom, morgans, ref, alt = np.loadtxt(grid, usecols=(1,2,4,5), unpack=True,
                                         dtype="i4,f8,U1,U1")
    totals = {kind: np.zeros(6, dtype=int) for kind in ("ge12", "ge8", "outside8", "genome")}
    for c in range(1, 23):
        cm = morgans[chrom == c]*100
        tv = ~np.isin(np.char.add(ref[chrom == c], alt[chrom == c]), ["AG","GA","CT","TC"])
        calls = []
        for path in pileups:
            with np.load(path, allow_pickle=False) as pile:
                r, a = [pile[f"{allele}_{c}"].astype(int) for allele in ("rc", "ac")]
                assert r.shape == a.shape == cm.shape
                calls.append(((r+a) >= 2, (r >= 2) & (a == 0), (a >= 2) & (r == 0)))
        (d1,r1,a1),(d2,r2,a2) = calls
        agree_or_oppose = (r1 | a1) & (r2 | a2)
        oppose = (r1 & a2) | (a1 & r2)
        near, long = np.zeros_like(cm, bool), np.zeros_like(cm, bool)
        for w in windows:
            if int(w["chrom"]) != c:
                continue
            mask = (cm >= float(w["start_cm"])) & (cm <= float(w["end_cm"]))
            near |= mask
            if float(w["len_cm"]) >= 12:
                long |= mask
        for name, use in (("ge12", long),("ge8", near),("outside8", ~near),("genome", np.ones_like(cm, bool))):
            totals[name] += [np.count_nonzero(use & m) for m in
                             (agree_or_oppose, oppose, d1 & d2, d1 & d2 & tv, oppose & tv, agree_or_oppose & tv)]
    assert list(totals["ge12"]) == [1716, 84, 2471, 502, 16, 351]
    assert list(totals["ge8"]) == [2235, 99, 3155, 623, 19, 442]
    assert list(totals["outside8"]) == [62569, 8144, 91265, 16873, 1546, 11781]
    assert np.array_equal(totals["ge8"] + totals["outside8"], totals["genome"])
    print("scope two_unanimous opposite depth2 depth2_tv opposite_tv two_unanimous_tv")
    for k, numbers in totals.items():
        print(k, *numbers)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
