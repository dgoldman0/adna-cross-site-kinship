"""Read-level test of the recurrent segment for I24591 and I24592 on Saipan."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import tempfile

import numpy as np

from toolkit import OUT, result_path
from adaptive import PILOT_FILE
from epi_alignments import (check_build, compile_counter, panel_targets,
                            source, stream)
from epi_reads import qc
from panels import PACIFIC, digest, read, write
from saipan_download import CACHE, FILES, IDS, PROJECT
from saipan_regions import STUDIES, check_specimens, focal, intervals
from saipan_selection import omitted
from saipan_stats import analyze, footprints, profile

DEST = OUT/"saipan"


def groups(bam, person):
    return library_groups(bam, person, "S"+person[1:]+".Y1.E2.L1")


def library_groups(bam, person, lib):
    check_build(bam)
    labels = {}
    for row in bam.header.to_dict()["RG"]:
        name = row["ID"]
        if (row.get("SM") != person or row.get("LB") != lib or "_half_"+lib+"_" not in name
                or name in labels):
            raise ValueError("Unexpected read group, treatment or sample")
        labels[name] = 0  # Separate lanes of one library, not independent replicates.
    if not labels:
        raise ValueError("No read groups")
    return labels


def context(snp):
    def saved(path):
        return read(result_path(path+".tsv"))
    people = read(PACIFIC/"outputs/pooled/roster.tsv")
    profiles = dict(pooled=saved("pacific/chromosomes"), late=saved("periods/late/chromosomes"))
    identity = check_specimens(people, profiles)
    forward, core = intervals(saved("stability/pairs"), saved("stability/draws"))
    table = saved("background/pairs")
    cases = []
    for s in STUDIES:
        cases.append({(r["id1"], r["id2"]) for r in table if r["study"] == s and
                      r["automatic"] == r["inferred_exceptional"] == "1"
                      and "known" not in r["groups"].split(",")})
    common = cases[0] & cases[1]
    if len(common) != 4:
        raise ValueError("Candidate list changed")
    p = panel_targets(snp, IDS, lambda r: "Saipan" in r["locality"], 43)
    locations = []
    for s, use in zip(STUDIES, (p.retained, p.retained_late), strict=True):
        best = max((r for r in table if r["study"] == s and (r["id1"], r["id2"]) in common),
                   key=lambda r: float(r["retained_cm"]))
        baseline, = [r for r in saved(f"regional/{s}/checks") if focal(r)]
        n, tv = int(use.sum()), int((use & p.tv).sum())
        if (not focal(best) or (n, tv) != (int(baseline["overlap"]), int(baseline["tv"]))
                or baseline["plain_regional"] != "segment"):
            raise ValueError(f"Wrong candidate, masks or archived comparison on {s}")
        profile_row, = [r for r in profiles[s] if focal(r)]
        ratios = [float(profile_row[f"chr{i}"]) for i in range(1, 23)]
        locations.append(dict(study=s, overlap=n, tv=tv, chr_min=min(ratios), chr_max=max(ratios),
                              votes=best["votes"], recurrent_cm=best["retained_cm"],
                              inferred_peers=best["inferred_peers"], rank=best["inferred_rank"]))
    spans, regions, controls, ticks = footprints(p, forward, core)
    return p, dict(specimens=identity, screening=locations, intervals=spans), regions, controls, ticks


def measure(snp, workers, pilot):
    p, tables, regions, controls, ticks = context(snp)
    tables["sources"] = read(OUT/"pacific/sources.tsv")
    for name in ("stability/pairs", "stability/draws", "background/pairs",
                 "pacific/chromosomes", "periods/late/chromosomes",
                 "regional/pooled/checks", "regional/late/checks"):
        path = result_path(name+".tsv")
        tables["sources"].append(dict(input_id=name+".tsv", size_bytes=path.stat().st_size,
                                      sha256=digest(path)))
    tables["selections"], selection = omitted(
        p, read(result_path("stability/pairs.tsv")), read(result_path("stability/draws.tsv")), pilot)
    mid = int(np.median(p.bp[regions["core"]]))
    windows = ((2, mid-125000),)
    with ThreadPoolExecutor(workers) as pool, tempfile.TemporaryDirectory(dir=CACHE) as tmp:
        files = list(pool.map(lambda item: source(item, CACHE, PROJECT), FILES))
        tables["inputs"] = files
        counter = compile_counter(tmp)
        jobs = [pool.submit(stream, person, CACHE/row["input_id"], counter, p,
                            read_groups=groups, extra_windows=windows)
                for person, row in zip(IDS, files[::2], strict=True)]
        people = [j.result() for j in jobs]
    tables["recounts"] = [dict(person=s.person, **r) for s in people for r in s.checks]
    x, y = profiles = [profile(s.counts, p.minor_first) for s in people]
    quality = qc(p, people, profiles)
    for row, s, v in zip(quality, people, profiles, strict=True):
        row.update(library="S"+s.person[1:]+".Y1.E2.L1", groups=len(s.groups),
                   first=int(v.a.sum()), second=int(v.b.sum()), other=int(v.other.sum()))
    tables["quality"] = quality
    analyze(p, people, x, y, regions, controls, ticks, tables, selection)
    return tables


def run(args):
    if not args.replay and args.out.exists() and any(args.out.iterdir()):
        raise ValueError("Use a fresh output directory or request --replay")
    tables = measure(args.snp, args.workers, args.pilot)
    with tempfile.TemporaryDirectory(dir=CACHE) as tmp:
        for name, rows in tables.items():
            path = args.out/(name+".tsv")
            target = Path(tmp)/path.name if args.replay else path
            write(target, rows)
            if args.replay and digest(path) != digest(target):
                raise ValueError(f"Replay mismatch in {path.name}")
        if args.replay and set(args.out.glob("*.tsv")) != {args.out/(k+".tsv") for k in tables}:
            raise ValueError("Unexpected result tables")
    print(len(tables), "tables", "identical" if args.replay else "written", flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--snp", type=Path, required=True)
    cli.add_argument("--pilot", type=Path, default=PILOT_FILE)
    cli.add_argument("--out", type=Path, default=DEST)
    cli.add_argument("--workers", type=int, choices=(1, 2), default=2)
    cli.add_argument("--replay", action="store_true")
    run(cli.parse_args())
