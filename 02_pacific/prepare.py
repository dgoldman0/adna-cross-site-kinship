"""Assemble two independent public Pacific panels on the AADR 2M map."""
import argparse
import csv
from collections import Counter, defaultdict
from hashlib import sha256
from io import TextIOWrapper
from pathlib import Path
import subprocess
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import numpy as np

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "outputs"
WORK = ROOT / "work"
PILOT = ROOT.parent / "01_viking_age_pilot" / "stage2_cross_site_p0_and_phmm_screen.py"
WINDOWS = {"early": (1, 650), "late": (1242, 1881)}
COUNTRIES = {"Federated States of Micronesia", "French Polynesia", "Guam", "Palau",
             "Papua New Guinea", "Solomon Islands", "Tonga", "Vanuatu", "Taiwan",
             "Indonesia", "Malaysia", "Philippines"}
PACKAGE = "2026_Feldman_Oceania"
AADR = "AADR v66.p1 doi:10.7910/DVN/FFIDCW"
FILES = {
    "v66.p1_1240K.aadr.PUB.anno": AADR,
    "v66.p1_2M_compatibility.aadr.patch.PUB.ind": AADR,
    "v66.p1_2M_compatibility.aadr.patch.PUB.snp": AADR,
    "2M.geno.zst": AADR,
    "FeldmanS1.xlsx": "Feldman et al. doi:10.1016/j.cell.2026.07.044 mmc4 Tables S1A and S1Q",
    "feldman.zip": "Poseidon community archive 2026_Feldman_Oceania 1.0.0 PRJEB102472",
}
ANNO, IND, SNP, GENO, TABLE, PLINK = FILES


def write(name, rows, fields=None):
    with (OUT / name).open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fields or rows[0].keys(), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read(name):
    with (OUT / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def digest(path):
    h = sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(4 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def period(year):
    return next((k for k, (a, b) in WINDOWS.items() if a <= year <= b), None)


def sheet(xlsx, number):
    strings = ["".join(t.text or "" for t in item.findall(".//{*}t"))
               for item in ET.fromstring(xlsx.read("xl/sharedStrings.xml"))]
    doc = ET.fromstring(xlsx.read(f"xl/worksheets/sheet{number}.xml"))
    for row in doc.find("{*}sheetData"):
        if int(row.get("r")) <= 2:
            continue
        data = {}
        for cell in row:
            v = cell.findtext("{*}v")
            if v:
                key = cell.get("r").rstrip("0123456789")
                data[key] = (strings[int(v)] if cell.get("t") == "s" else v).strip()
        if data:
            yield data


def aadr_records(path, indices):
    best = {}
    with path.open(encoding="utf-8") as f:
        reader = csv.reader(f, delimiter="\t")
        next(reader)
        for fields in reader:
            r = [v.strip() for v in fields]
            if r[16] not in COUNTRIES and not (r[16] == "USA" and "Saipan" in r[15]):
                continue
            if r[0] not in indices or not r[47].upper().startswith(("PASS", "PROVISIONAL_PASS", "MERGE_PASS")):
                continue
            if not r[26].isdigit() or int(r[26]) < 15000 or not float(r[10]) > 0:
                continue
            if r[2] not in best or int(r[26]) > int(best[r[2]][26]):
                best[r[2]] = r
    for r in best.values():
        year = 1950 - float(r[10])
        if period(year):
            yield dict(period=period(year), role="PRIMARY", source="AADR", source_row=indices[r[0]],
                       genetic_id=r[0], master_id=r[2], skeletal_code=r[3], sex=r[30], pub=r[5],
                       doi=r[7], date_ce=year, full_date=r[12], group_id=r[14], locality=r[15],
                       country=r[16], lat=r[17], lon=r[18], data_type=r[21], udg=r[44],
                       snps_1240k=int(r[26]), y_haplo=r[34], mt_haplo=r[38],
                       aadr_family_rel=r[31], assessment=r[47])


def feldman_records(z, xlsx):
    table = {r["A"]: r for r in sheet(xlsx, 1) if "J" in r and "excluded" not in r["A"]}
    samples = list(csv.DictReader(TextIOWrapper(z.open(PACKAGE + ".janno")), delimiter="\t"))
    fam = [line.split()[1].decode() for line in z.read(PACKAGE + ".fam").splitlines()]
    assert fam == [s["Poseidon_ID"] for s in samples]
    assert set(table) == {s["Individual_ID"] for s in samples}
    rows = []
    for index, s in enumerate(samples):
        m = s["Individual_ID"]
        r = table[m]
        year, low, high = (1950 - float(r[k]) for k in "JKL")
        if not period(year) or int(s["Nr_SNPs"]) < 15000:
            continue
        assert low <= year <= high and s["Genotype_Ploidy"] == "haploid"
        rows.append(dict(period=period(year), role="PRIMARY", source="Poseidon", source_row=index,
                         genetic_id=fam[index], master_id=m, skeletal_code=r["B"], sex=s["Genetic_Sex"],
                         pub="FeldmanCell2026", doi="https://doi.org/10.1016/j.cell.2026.07.044",
                         date_ce=year, full_date=f"{low:g}-{high:g} CE ({r['M']}, S1A)", group_id=r["G"],
                         locality=r["D"], country=r["F"].replace("_", " "), lat=r["H"], lon=r["I"],
                         data_type=s["Capture_Type"], udg=s["UDG"], snps_1240k=int(s["Nr_SNPs"]),
                         y_haplo=s["Y_Haplogroup"], mt_haplo=s["MT_Haplogroup"],
                         aadr_family_rel="..", assessment="S1A included"))
    seen = set()
    for r in sorted(rows, key=lambda r: -r["snps_1240k"]):
        mid = r["master_id"]
        if mid in seen:
            assert mid == "SIG050_053"
            r["role"] = "SELF_CTRL"
        seen.add(mid)
    return rows, len(fam)


def published_controls(xlsx, rows):
    """Collapse S1Q library comparisons, retaining consistently supported first degrees."""
    aliases = {r["genetic_id"].split(".")[0]: r["master_id"] for r in rows}
    periods = {r["master_id"]: r["period"] for r in rows}
    evidence = defaultdict(list)
    for r in sheet(xlsx, 17):
        a, b = [aliases.get(v.split(".")[0]) for v in r["A"].split("_._")]
        if not a or not b or a == b or periods[a] != periods[b]:
            continue
        if float(r["D"]) >= 5:
            evidence[tuple(sorted((a, b)))].append((r["B"], float(r["D"])))
    return [dict(period=periods[a], master1=a, master2=b, relation=max(obs, key=lambda x: x[1])[0],
                 max_llr=round(max(x[1] for x in obs), 4))
            for (a, b), obs in sorted(evidence.items())
            if all(label in ("Parent-Child", "Siblings") for label, _ in obs)]


def stream_aadr(path, n, nmarkers, rows):
    selected = {r["source_row"]: r["genetic_id"] for r in rows}
    data = {}
    with subprocess.Popen(["zstdcat", str(path)], stdout=subprocess.PIPE, bufsize=4 << 20) as p:
        header = p.stdout.read(48).split(b"\0")[0].split()
        assert header[0] == b"TGENO" and list(map(int, header[1:3])) == [n, nmarkers]
        size = (nmarkers + 3) // 4
        for i in range(n):
            buf = p.stdout.read(size)
            if len(buf) != size:
                raise IOError(f"Short TGENO row {i}")
            if i in selected:
                data[selected[i]] = np.frombuffer(buf, dtype=np.uint8)
        assert not p.stdout.read(1) and p.wait() == 0
    assert len(data) == len(rows)
    return data


def harmonize(snp, z, rows, n):
    # Key by physical position. Never strand-flip or use genetic map distance as identity.
    lookup = {}
    with snp.open("rb") as f:
        for i, line in enumerate(f):
            _, chrom, _, pos, ref, alt = line.split()
            if 1 <= int(chrom) <= 22:
                key = (int(chrom), int(pos))
                lookup[key] = None if key in lookup else (i, ref, alt)
    nmarkers = i + 1
    counts = Counter()
    seen, matched = set(), {}
    with z.open(PACKAGE + ".bim") as f:
        for j, line in enumerate(f):
            chrom, _, _, pos, a, b = line.split()
            if not chrom.isdigit() or not 1 <= int(chrom) <= 22:
                counts["non_autosomal"] += 1
                continue
            key = (int(chrom), int(pos))
            if key in seen:
                counts["duplicate_position"] += 1 + int(key in matched)
                matched.pop(key, None)
                continue
            seen.add(key)
            hit = lookup.get(key)
            if not hit:
                counts["absent_or_ambiguous"] += 1
                continue
            i, ref, alt = hit
            if a == b or a not in (b"A", b"C", b"G", b"T") or {a, b} != {ref, alt} or b not in (b"A", b"C", b"G", b"T"):
                counts["allele_mismatch"] += 1
                continue
            matched[key] = (i, j, int(ref == b))
    nbim = j + 1
    dest, src, swap = np.array(list(matched.values()), dtype=np.int64).T
    del matched, lookup, seen
    counts.update(same_order=int((swap == 0).sum()), reverse_order=int(swap.sum()))
    assert sum(counts.values()) == nbim
    bed = z.read(PACKAGE + ".bed")
    assert bed[:3] == b"\x6c\x1b\x01"
    codes = np.frombuffer(bed, dtype=np.uint8, offset=3).reshape(nbim, (n + 3) // 4)
    # PLINK 00/11 are homozygous BIM A1/A2. TGENO stores copies of SNP allele 1.
    decode = np.array([[2, 3, 3, 0], [0, 3, 3, 2]], dtype=np.uint8)
    packed, heterozygotes = {}, 0
    for r in rows:
        k = r["source_row"]
        calls = (codes[src, k // 4] >> (2 * (k % 4))) & 3
        heterozygotes += int((calls == 2).sum())
        x = np.full(((nmarkers + 3) // 4) * 4, 3, dtype=np.uint8)
        x[dest] = decode[swap, calls]
        packed[r["genetic_id"]] = (x[::4] << 6) | (x[1::4] << 4) | (x[2::4] << 2) | x[3::4]
    write("alignment.tsv", [dict(aadr_markers=nmarkers, poseidon_markers=nbim, **dict(sorted(counts.items())),
                                 heterozygotes_masked=heterozygotes)])
    return nmarkers, packed, dest


def check_panel(rows, packed, dest, label):
    # Compare allele frequencies between archives without borrowing from another period.
    freqs = []
    for source in ("AADR", "Poseidon"):
        n, total = np.zeros((2, len(dest)))
        for r, data in zip(rows, packed):
            if r["source"] != source or r["role"] != "PRIMARY":
                continue
            x = (data[dest // 4] >> (6 - 2 * (dest % 4))) & 3
            n += x != 3
            total += np.where(x == 3, 0, 0.5 * x)
        freqs.append(np.where(n >= 5, total / np.maximum(n, 1), np.nan))
    mask = np.isfinite(freqs).all(axis=0)
    corr = np.corrcoef(np.array(freqs)[:, mask])[0, 1]
    print(label, int(mask.sum()), corr, flush=True)
    assert mask.sum() > 10000 and corr > 0.5, "Check PLINK and TGENO allele orientation"
    return dict(period=label, shared_sites_min5=int(mask.sum()), allele_frequency_r=round(corr, 5))


def main(folder):
    OUT.mkdir(exist_ok=True)
    WORK.mkdir(exist_ok=True)
    hashes = [dict(input_id=name, public_source_accession=source,
                   size_bytes=(folder / name).stat().st_size, sha256=digest(folder / name))
              for name, source in FILES.items()]
    with (folder / IND).open() as f:
        indices = {line.split()[0]: i for i, line in enumerate(f)}
    aa = list(aadr_records(folder / ANNO, indices))
    with ZipFile(folder / PLINK) as z, ZipFile(folder / TABLE) as xlsx:
        pp, n = feldman_records(z, xlsx)
        controls = published_controls(xlsx, pp)
        print("Archive rows", Counter(r["period"] for r in aa), Counter(r["period"] for r in pp), flush=True)
        nmarkers, data, dest = harmonize(folder / SNP, z, pp, n)
    data.update(stream_aadr(folder / GENO, len(indices), nmarkers, aa))
    checks, roster = [], []
    for label, expected in (("early", 79), ("late", 223)):
        rows = sorted((r for r in aa + pp if r["period"] == label),
                      key=lambda r: (r["role"], r["source"], r["source_row"]))
        prim = [r["master_id"] for r in rows if r["role"] == "PRIMARY"]
        assert len(prim) == len(set(prim)) == expected
        for i, r in enumerate(rows):
            r["idx"] = i
            r["damage"] = int("_d." in r["genetic_id"] or r["genetic_id"].endswith("_d")
                              or r["master_id"].endswith("_pmd"))
        ids = [r["genetic_id"] for r in rows]
        packed = np.stack([data[k] for k in ids])
        checks.append(check_panel(rows, packed, dest, label))
        np.savez(WORK / f"{label}.npz", genetic_id=ids, packed_mat=packed)
        roster.extend(rows)
    write("inputs.tsv", hashes)
    write("orientation.tsv", checks)
    write("roster.tsv", roster)
    write("published_controls.tsv", controls)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path, help="directory containing the six public input files")
    main(cli.parse_args().folder)
