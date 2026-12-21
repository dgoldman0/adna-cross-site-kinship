"""Descriptive evidence from the published samples and completed Armenia screen."""

from itertools import permutations
from pathlib import Path
import argparse

from families import (
    ANCHOR,
    ARMENIA,
    BASE,
    BEN,
    OUT,
    TESTS,
    digest,
    pair,
    read,
    require,
    roster,
    write,
)
from armenia import SEVAN, publication
from limits import calendars
from sources import tables

# Southern Arc Data S1, column V in rows 134 and 143 (Bagheri-Tchala Family A).
FATHERS_SONS = ("I14065", "I14619", "I14617", "I16216")
ROLES = {
    **{person: "target" for q in TESTS for person in q},
    **{person: "relative" for person in ANCHOR.values()},
    **{person: "reference" for person in FATHERS_SONS},
}


def review(src, out):
    """Keep the lower-coverage screen separate from the ranked sample."""
    scored = [r for r in read(BASE / "measurements/main.tsv") if r["status"] == "scored"]
    require(len(scored) == len({pair(r) for r in scored}) == 7258, "Primary denominator")
    regional = {(r["fit"], pair(r)): r for r in read(BASE / "review.tsv")}
    comparisons = []
    for edge in read(BASE / "relationships.tsv"):
        q = pair(edge)
        group = edge["group"]
        lower = group == "lower"
        original = regional["lower" if lower else "main", q]
        require(
            original["status"] == "scored" and original["recorded"] == edge["recorded"],
            "Pair record",
        )
        item = dict(
            a=q[0],
            b=q[1],
            role="lower" if lower else "target" if q in TESTS else "control",
            recorded=edge["recorded"],
            source=edge["support"],
            rows=edge["family_rows"],
            overlap=original["overlap"],
            transversions=original["tv"],
            screen=original["original"],
            action=original["action"],
        )
        for key, suffix in [("ratio", "all"), ("ratio_tv", "tv")]:
            ratio = float(original[key])
            item["deficit_pct_" + suffix] = f"{(1 - ratio) * 100:.3f}"
            # Count strictly smaller ratios so ties share a rank.
            item["rank_" + suffix] = (
                ".." if lower else 1 + sum(float(r[key]) < ratio for r in scored)
            )
        comparisons.append(item)
    write(out, "reference_pairs", comparisons)

    dates = calendars()["publication"]
    runs = {r["person"]: r["lab"] for r in read(src / "beniamin.tsv") if r["person"] in BEN}
    (t19, b17), (t1, b7) = sorted(TESTS)

    def distance(a, c):
        # Signed interval separation, negative for the length of an overlap.
        return max(dates[a][0], dates[c][0]) - min(dates[a][1], dates[c][1])

    assignments = []
    for x, y in permutations(sorted(BEN), 2):
        status = (
            "published"
            if (x, y) == (b17, b7)
            else "exchanged"
            if (x, y) == (b7, b17)
            else "alternative"
        )
        assignments.append(
            dict(
                assignment=status,
                interval_for_burial17=x,
                lab17=runs[x],
                interval_for_burial7=y,
                lab7=runs[y],
                tomb19_years=distance(t19, x),
                tomb1_years=distance(t1, y),
            )
        )
    write(out, "date_assignments", assignments)


def inventory(out, runs, arc=SEVAN.parent / "work/arc.zip", folder=ARMENIA / "work"):
    """Extract sample metadata and public alignment identifiers. No sequence files are read."""
    data = roster()
    manifest = {r["input_id"]: r["sha256"] for r in read(OUT / "inputs.tsv")}
    require(digest(folder / "supp2.zip") == manifest["supp2.zip"], "Beniamin sample table")
    published, books = publication(arc)
    require(all(manifest[r["input_id"]] == r["sha256"] for r in published), "Southern Arc tables")
    samples = next(tables(folder))
    arc_rows = {r["B"]: (i, r) for i, r in books["DataS1"] if r.get("B") in ROLES}
    for i in (134, 143):
        family = dict(books["DataS1"])[i]["V"]
        require("I14065-I14619 as brothers" in family and "I16216-I14617" in family, "Family A")
    files = read(runs) + read(BASE / "alignments.tsv")
    rows = []
    for k, role in sorted(ROLES.items()):
        p = data[k]
        if k in BEN:
            i, s = samples[k]
            require(s["burial_id"] == p["skeletal_code"] and s["excluded"] == "False", k)
            depth, sites = s["coverage"], int(float(s["snps_1240k"]))
            matches = [
                r
                for r in files
                if r["sample_alias"] == k and r["experiment_alias"] == k + "_mapped"
            ]
        else:
            i, s = arc_rows[k]
            require(s["AF"] == p["libraries"] and s["R"] == "1" and s["U"] == p["sex"], k)
            depth, sites = s["S"], int(s["T"])
            matches = [
                r for r in files if r["sample_alias"] == k and r.get("library_name") == k + ".1240K"
            ]
        require(len(matches) == 1, "One nuclear run expected for " + k)
        run = matches[0]
        uri, nbytes, checksum = [
            run["submitted_" + f].split(";")[0] for f in ("ftp", "bytes", "md5")
        ]
        require(uri.endswith(".bam") and run["run_accession"] in uri, "BAM location")
        rows.append(
            dict(
                person=k,
                role=role,
                site=p["site"],
                specimen=p["skeletal_code"],
                assay=p["assay"],
                publication_table="Antonio S2" if k in BEN else "Southern Arc S1",
                row=i,
                depth_x=f"{float(depth):.6f}",
                published_sites=sites,
                archive_sites=p["markers"],
                sample=run["sample_accession"],
                run=run["run_accession"],
                bam_bytes=nbytes,
                bam_md5=checksum,
                url="https://" + uri,
            )
        )
    write(out, "runs", rows)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, required=True)
    cli.add_argument("--runs", type=Path, required=True)
    for key in ["arc", "folder"]:
        cli.add_argument("--" + key, type=Path, default=argparse.SUPPRESS)
    args = cli.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    inventory(**vars(args))
