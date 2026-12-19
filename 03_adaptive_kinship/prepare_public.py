"""Rebuild all three panels from six verified public files and the archived rosters."""
import argparse
import csv
from pathlib import Path
import sys
import tempfile
from zipfile import ZipFile

import numpy as np

from panels import ROOT, PACIFIC, VIKING, digest, read, write

sys.path.insert(0, str(PACIFIC))
import prepare
from prepare import ANNO, IND, SNP, GENO, PLINK, TABLE


def medieval(folder, indices):
    best = {}
    with (folder / ANNO).open(encoding="utf-8") as f:
        reader = csv.reader(f, delimiter="\t")
        next(reader)
        for fields in reader:
            r = [s.strip() for s in fields]
            if not r[15].startswith(("Erfurt (", "Norwich (")) or r[0] not in indices:
                continue
            if not r[47].upper().startswith(("PASS", "PROVISIONAL_PASS", "MERGE_PASS")) or int(r[26]) < 15000:
                continue
            if r[2] not in best or (-int(r[26]), r[0]) < (-int(best[r[2]][26]), best[r[2]][0]):
                best[r[2]] = r
    rows = [dict(genetic_id=r[0], master_id=r[2], role="PRIMARY", source_row=indices[r[0]],
                 skeletal_code=r[3], pub=r[5], doi=r[7], date_ce=1950-float(r[10]), locality=r[15],
                 country=r[16], lat=r[17], lon=r[18], snps_1240k=r[26], sex=r[30], mt_haplo=r[38],
                 y_haplo=r[34], aadr_family_rel=r[31], assessment=r[47])
            for r in sorted(best.values(), key=lambda r: r[0])]
    assert len(rows) == 36 and sum(r["country"] == "Germany" for r in rows) == 31
    return rows


def extract(folder):
    expected = {IND, SNP, GENO, ANNO, TABLE, PLINK}
    files = [r for r in read(PACIFIC / "outputs/inputs.tsv") if r["input_id"] in expected]
    if {r["input_id"] for r in files} != expected:
        raise ValueError("Incomplete public manifest")
    for r in files:
        if digest(folder / r["input_id"]) != r["sha256"]:
            raise ValueError(f"Wrong public release for {r['input_id']}")
    with (folder / IND).open() as f:
        indices = {line.split()[0]: i for i, line in enumerate(f)}
    panels = {"pacific": read(PACIFIC / "outputs/pooled/roster.tsv"),
              "viking": read(VIKING / "outputs/viking_roster.tsv"),
              "medieval": medieval(folder, indices)}
    selected = {}
    for rows in panels.values():
        for r in rows:
            if r.get("source", "AADR") == "AADR":
                gid = r["genetic_id"]
                selected[gid] = dict(genetic_id=gid, source_row=indices[gid])
    work = ROOT / "work"
    work.mkdir(exist_ok=True)
    # The existing harmonizer writes one audit table. Isolate it from the
    # original study and compare with that study's saved alignment record.
    with ZipFile(folder / PLINK) as z, ZipFile(folder / TABLE) as xlsx:
        extra, n = prepare.feldman_records(z, xlsx)
        source = {r["genetic_id"]: int(r["source_row"]) for r in panels["pacific"]
                  if r["source"] == "Poseidon"}
        if source != {r["genetic_id"]: r["source_row"] for r in extra}:
            raise ValueError("Public archive row mismatch")
        original = prepare.OUT
        with tempfile.TemporaryDirectory(dir=work) as tmp:
            try:
                prepare.OUT = Path(tmp)
                nmarkers, data, dest = prepare.harmonize(folder / SNP, z, extra, n)
                if read(Path(tmp)/"alignment.tsv") != read(original/"alignment.tsv"):
                    raise ValueError("Public marker alignment changed")
            finally:
                prepare.OUT = original
    data.update(prepare.stream_aadr(folder / GENO, len(indices), nmarkers, list(selected.values())))
    snp_hash = next(r["sha256"] for r in files if r["input_id"] == SNP)
    for name, rows in panels.items():
        ids = [r["genetic_id"] for r in rows]
        packed = np.stack([data[k] for k in ids])
        if name == "pacific":
            for period in ("early", "late"):
                subset = [r for r in rows if r["period"] == period]
                prepare.check_panel(subset, [data[r["genetic_id"]] for r in subset], dest, period)
        np.savez(work / f"{name}.npz", genetic_id=ids, packed_mat=packed, snp_sha256=snp_hash)
        print(name, len(ids), "records including same-person controls", flush=True)
    write(ROOT / "outputs/medieval_roster.tsv", panels["medieval"])
    write(ROOT / "outputs/inputs.tsv", files)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    extract(cli.parse_args().folder)
