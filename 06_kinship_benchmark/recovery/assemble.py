"""Prepare coded analysis panels and a separate, restricted publication crosswalk."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
from pathlib import Path
import re
import sys

import numpy as np

from sourcebook import rows

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(HERE.parent), str(ROOT/"02_pacific")]
from calibrate import check, digest, read, write, MAP
from prepare import ANNO, IND, SNP, GENO, stream_aadr

SOURCE = dict(S="10.1038/s41586-024-07651-2", V="10.1038/s41586-024-08418-5")
SITES = dict(S=["Frälsegården", "Rössberga", "Hjelmars rör", "Landbogården",
                "Nästegården", "Firse sten", "Holma"],
             V=["Mödling-An der Goldenen Stiege", "Leobersdorf", "Csokorgasse"])
CODE = re.compile(r"(?:MGS|LEO|CSK)\d{3}")
PRIOR = ["01_viking_age_pilot/outputs/viking_roster.tsv", "02_pacific/outputs/pooled/roster.tsv",
         "02_pacific/outputs/roster.tsv", "03_adaptive_kinship/outputs/medieval_roster.tsv",
         "04_eastern_mediterranean/outputs/people.tsv", "05_americas/outputs/people.tsv",
         "05_americas/sweep/outputs/people.tsv", "05_americas/continent/outputs/people.tsv"]


def previous():
    masters, assays, bones = set(), set(), set()
    for file in PRIOR:
        for r in read(ROOT/file):
            masters.add(r["master_id"])
            assays.add(r.get("genetic_id", r.get("id")))
            bones.add((r.get("skeletal_code", ""), r.get("locality", r.get("site"))))
    return masters, assays, bones


def annotations(folder):
    with (folder/ANNO).open(encoding="utf8", newline="") as h:
        reader = csv.reader(h, delimiter="\t")
        next(reader)
        for row in reader:
            for group, doi in SOURCE.items():
                if row[7].strip().endswith(doi):
                    yield group, [s.strip() for s in row]


def source_checks(folder):
    sw, labs, blocks, flagged = {}, set(), set(), set()
    for _, row in rows(folder, "S", 1, 1):
        if row.get("C") == "Sweden" and row.get("A"):
            for specimen in row["B"].split(","):
                name = specimen.strip().lower()
                check(name not in sw, "Ambiguous Swedish specimen")
                sw[name] = row["A"], row["D"].casefold()
    for _, r in rows(folder, 1, 1, 2):
        if r.get("B"):
            labs.add(r["B"])
    for _, r in rows(folder, 1, 2, 3):
        for col in ("C", "F", "I"):
            flagged.update(CODE.findall(r.get(col, "")))
    for sheet, skip in ((1, 3), (2, 4)):
        for _, r in rows(folder, 5, sheet, skip):
            blocks.update(CODE.findall(" ".join(r.values())))
    return sw, labs, blocks, flagged


def inventory(folder, sources, restricted):
    sw, labs, blocks, flagged = source_checks(sources)
    old, prior, bones = previous()
    index = {l.split()[0]: i for i, l in enumerate((folder/IND).read_text().splitlines())}
    audit, master, aliases = [], defaultdict(list), defaultdict(set)
    quarantine = defaultdict(set)
    for group, r in annotations(folder):
        g, m, sk, site = r[0], r[2], r[3], r[15].split(" (")[0]
        record = dict(pop=group, site=site, master=m, assay=g, specimen=sk, sex=r[30],
                      mt=r[38], y=r[34], markers=r[26], assessment=r[47], disposition="pending")
        audit.append(record)
        if site not in SITES[group]:
            record["disposition"] = "other_site"
            continue
        if group == "S":
            matches = {sw[s.strip().lower()] for s in sk.split(",") if s.strip().lower() in sw}
            check(all(place == site.casefold() for _, place in matches), "Sample site differs")
            aliases[m].update(k for k, _ in matches)
        else:
            aliases[m].update(CODE.findall(sk))
            aliases[m].add(m)
            check(m in labs, "Missing published lab code")
        if (g not in index or m in ("", "..", "n/a") or not float(r[10]) > 0):
            record["disposition"] = "missing_or_not_ancient"
        elif not r[47].upper().startswith(("PASS", "PROVISIONAL_PASS", "MERGE_PASS")):
            record["disposition"] = "assessment"
        elif not r[26].isdigit() or int(r[26]) < 15000:
            record["disposition"] = "coverage"
        else:
            check(m not in old and g not in prior and (sk, r[15]) not in bones, "Development overlap")
            master[m].append((r, record))

    kept, cohort = {}, []
    for m, candidates in master.items():
        (r, record), *others = sorted(candidates, key=lambda t: (-int(t[0][26]), t[0][0]))
        group, site = record["pop"], record["site"]
        for _, other in others:
            other["disposition"] = "alternate"
        if (group == "V" and aliases[m] & blocks) or len(aliases[m]) != 1:
            reason = "identity"
        elif group == "V" and aliases[m] & flagged:
            reason = "source_contamination"
        else:
            reason = "primary"
        record["disposition"] = reason
        if reason != "primary":
            quarantine[reason].add(m)
            continue
        pub, = aliases[m]
        check(pub.casefold() == m.split("_")[0].casefold(), "Source alias disagreement")
        check(pub not in kept, "Repeated source ID")
        kept[pub] = m
        cohort.append(dict(pop=group, site=site, master=m, assay=r[0], published=pub,
                           lat=r[17], lon=r[18], date=r[12], date_method=r[9],
                           damage=int("_d." in r[0] or r[0].endswith("_d") or m.endswith("_pmd"))))
    write(restricted/"assays.tsv", audit)
    result, fits = [], []
    for group in SOURCE:
        people = sorted((r for r in cohort if r["pop"] == group),
                        key=lambda r: hashlib.sha256(("recovery-v1|"+r["master"]).encode()).digest())
        for i, r in enumerate(people):
            r["code"] = f"{group}{i:04}"
        result.extend(people)
        for number, site in enumerate(["pooled"] + SITES[group]):
            chosen = [r for r in people if number == 0 or r["site"] == site]
            name = group+str(number)
            fits.append(dict(panel=name, people=len(chosen), possible=len(chosen)*(len(chosen)-1)//2,
                             status="fit" if len(chosen) >= 12 else "under_12"))
    write(restricted/"key.tsv", result)
    stats = Counter((r["pop"], r["disposition"]) for r in audit)
    write(restricted/"inventory.tsv", [dict(pop=g, reason=k, assays=v) for (g,k),v in sorted(stats.items())])
    for t in fits:
        print(t)
    print("Disposition counts", sorted(stats.items()))
    return result, fits, index


def extract(folder, out, cohort, fits, index):
    with (folder/SNP).open() as h:
        coord = np.fromiter((int(c)*10**9 + int(float(bp))
                             for _, c, _, bp, _, _ in map(str.split, h)), dtype=np.int64)
    _, inverse, counts = np.unique(coord, return_inverse=True, return_counts=True)
    repeats = np.flatnonzero((counts[inverse] > 1) & (coord >= 10**9) & (coord < 23*10**9))
    samples = [dict(source_row=index[r["assay"]], genetic_id=r["assay"]) for r in cohort]
    data = stream_aadr(folder/GENO, len(index), len(coord), samples)
    for fit in fits:
        if fit["status"] != "fit":
            continue
        name = fit["panel"]
        pop, num = name[0], int(name[1:])
        people = [r for r in cohort if r["pop"] == pop and (not num or r["site"] == SITES[pop][num-1])]
        base = out/name
        base.mkdir()
        packed = np.stack([data[r["assay"]] for r in people])
        hets = 0
        for offset, shift in enumerate((6, 4, 2, 0)):
            het = ((packed >> shift) & 3) == 1
            hets += int(het.sum())
            packed[het] |= 3 << shift
            packed[:, repeats[repeats % 4 == offset] // 4] |= 3 << shift
        write(base/"panel.tsv", [dict(master_id=r["code"], genetic_id=r["code"],
                                     role="PRIMARY", damage=r["damage"]) for r in people])
        np.savez(base/"panel.npz", genetic_id=np.array([r["code"] for r in people]),
                 packed_mat=packed, snp_sha256=MAP)
        write(base/"prepared.tsv", [dict(people=len(people), repeated_positions=len(repeats),
              masked_hets=hets, roster_sha256=digest(base/"panel.tsv"), packed_sha256=digest(base/"panel.npz"))])
    write(out/"fits.tsv", fits)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("archive", type=Path)
    cli.add_argument("work", type=Path)
    cli.add_argument("--inventory", action="store_true")
    a = cli.parse_args()
    for item in read(HERE/"outputs/inputs.tsv"):
        k = item["input_id"]
        if k in (ANNO,IND,SNP,GENO) or k.startswith("41586"):
            path = (a.work/"sources" if k.startswith("41586") else a.archive)/k
            check(digest(path) == item["sha256"] and path.stat().st_size == int(item["size_bytes"]), k)
    vault = a.work/"restricted"
    vault.mkdir(mode=0o700, exist_ok=True)
    sal = inventory(a.archive, a.work/"sources", vault)
    if not a.inventory:
        out = a.work/"coded"
        out.mkdir(mode=0o700)
        extract(a.archive, out, *sal)
