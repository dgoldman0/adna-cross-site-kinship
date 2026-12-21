"""Review family and interval candidates against the pinned publication and tools."""
import argparse
from pathlib import Path
import re

from roster import (OUT, ROOT, PANEL, TABLE, PIN, read, require, sheet, digest, write)
from report import key


def review(src, out, table):
    require(digest(table) == TABLE, "Wrong sample table")
    target = {x for r in read(src/"families.tsv") for x in key(r)}
    people = {p["master_id"]: p for p in read(src/"people.tsv")}
    rows = []
    for n, row in sheet(table.read_bytes()):
        k = row.get("E")
        if k not in target:
            continue
        p = people[k]
        require(row["X"] == p["sex"] and row["Q"] == p["mt"], "Check sex and mtDNA for " + k)
        require(row["L"] in p["libraries"].split(","), "Check published library for " + k)
        match = re.match(r"Family (\d+) ", row["Z"])
        require(match or "no relatives detected" in row["Z"], "Unresolved family membership " + k)
        rows.append(dict(master_id=k, sample_row=n, family=match[1] if match else "-",
                         library=row["L"], sex=row["X"], mt=row["Q"], published_y=row["Y"], archive_y=p["y"],
                         skeletal_code=p["skeletal_code"], archive_warning=p["warnings"]))
    require({r["master_id"] for r in rows} == target and len(rows) == len(target), "Missing published assay")
    write(out, "publication", rows)


def dependencies(out, builder):
    rows = []
    for folder in ("genetic_network", "genetic_kinship"):
        for path in sorted((builder/folder).rglob("*")):
            if path.suffix in (".py", ".cpp", ".hpp", ".h") and "tests" not in path.parts:
                rows.append(dict(source="genetic-network-discovery", revision=PIN,
                                 path=path.relative_to(builder), sha256=digest(path)))
    for path in [PANEL/"first.tsv", ROOT/"01_viking_age_pilot/stage2_cross_site_p0_and_phmm_screen.py",
                 ROOT/"02_pacific/prepare.py", ROOT/"02_pacific/outputs/inputs.tsv",
                 ROOT/"08_joint_pedigrees/observations.py", ROOT/"08_joint_pedigrees/study.py",
                 ROOT/"14_south_caucasus/lake_sevan/cohort.py",
                 *sorted((ROOT/"03_adaptive_kinship").glob("*.py")),
                 *sorted((ROOT/"03_adaptive_kinship").glob("*.c"))]:
        rows.append(dict(source="adna-cross-site-kinship", revision="4f9a783",
                         path=path.relative_to(ROOT), sha256=digest(path)))
    write(out, "dependencies", rows)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--table", type=Path, required=True)
    cli.add_argument("--builder", type=Path, required=True)
    args = cli.parse_args()
    review(OUT, OUT, args.table)
    dependencies(OUT, args.builder)
