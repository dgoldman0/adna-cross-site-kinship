"""Check the saved panel and assays offline. Optionally replay source and read checks."""

import argparse
from collections import Counter, defaultdict
from importlib.util import spec_from_file_location, module_from_spec
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

from iron import (
    ADD,
    BASE,
    CASE,
    NAMES,
    OLD,
    OUT,
    PREV,
    ROOT,
    UNION,
    TARREGA,
    assemble,
    check_people,
    digest,
    panel,
    pins,
    plan,
    read,
    records,
    require,
    write,
)
from results_iron import REPORTS, RAW, NETWORK, MT_FILES, ITEMS, derive, manifest, pair, publication
from maternal import PATH, I1C, compare
from extend import run
from capture import extract
from fetch_mt import fetch

M = OUT / "measurements"


def table(name, base=OUT):
    rows = read(base / (name + ".tsv"))
    require(all(None not in r and None not in r.values() for r in rows), name)
    return rows


def identical(folder, names):
    for f in names:
        require(digest(folder / f) == digest(OUT / f), "Changed " + f)


def sources():
    files = table("inputs")
    require(
        len(files) == len({r["input_id"] for r in files}) == 41 and files[:4] == pins(), "Inputs"
    )
    for r in files:
        k = r["input_id"]
        if r["public_source_accession"].startswith("adna-cross-site-kinship "):
            require(digest(ROOT / k) == r["sha256"], k)
        if k in REPORTS:
            require(digest(OUT / "source" / k) == r["sha256"], k)
    for dep in read(BASE / "dependencies.tsv"):
        if dep["source"] == "study":
            require(digest(ROOT / dep["path"]) == dep["sha256"], dep["path"])
    expected = {"measurements/" + n for n in RAW} | {k + ".tsv" for k in MT_FILES}
    replay = table("replay")
    require(len(replay) == 41 and {r["file"] for r in replay} == expected, "Replay")
    for r in replay:
        require(
            digest(OUT / r["file"]) == r["sha256"] == r["reverse_sha256"], "Replay " + r["file"]
        )
    with TemporaryDirectory() as tmp:
        derive(OUT, Path(tmp))
        identical(Path(tmp), [n + ".tsv" for n in ITEMS])


def network(people):
    before = records(OLD / "panel.jsonl")
    now = records(OUT / "mediterranean.jsonl")
    require(
        now[1 : len(before)] == before[1:]
        and now[0]["original"] == digest(OLD / "panel.jsonl")
        and now[0]["inputs"] == digest(OUT / "additions.tsv"),
        "Original records",
    )
    extra = now[len(before) :]
    require(
        len(extra) == 5
        and {r["master_id"] for r in extra} == ADD
        and all(
            r["kind"] == "person"
            and not r["root"]
            and not r["reserved"]
            and r["id"] == people[r["master_id"]]["genetic_id"]
            for r in extra
        ),
        "Additions",
    )
    ids = {p["id"] for p in now if p["kind"] == "person"}
    links = [r for r in now if r["kind"] == "link"]
    require(len(ids) == 85 and len(links) == 21 and len(set(map(pair, links))) == 5, "Panel size")
    sha = digest(OUT / "mediterranean.jsonl")
    family = records(OUT / "evidence.jsonl")
    old = records(OLD / "evidence.jsonl")
    require(
        [dict(r, release=sha) for r in old] == family[: len(old)]
        and {r["person"] for r in family if r["kind"] == "birth"} == ids
        and len(family) == len(old) + 5,
        "Pedigree",
    )
    calls = records(OUT / "lineages.jsonl")
    require(
        calls[0]["release"] == sha
        and len([r for r in calls if r.get("person") in {p["id"] for p in extra}]) == 9,
        "Panel lineage records",
    )
    require(len(table("reach")) == 8 and all(r["reached"] == "0" for r in table("reach")), "Roots")
    require({r["person"] for r in table("publication")} == ADD, "Published people")


def scoring(people):
    spec = spec_from_file_location("regional_checks", ROOT / "20_middle_east/verify.py")
    tests = module_from_spec(spec)
    spec.loader.exec_module(tests)
    expected = {
        "pacific": set(map(pair, read(PREV / "identity_review.tsv"))),
        "middle_east": {("IRN23", "IRN25")},
    }
    checked = 0
    for name in NAMES:
        selection, targets = panel(people, name)
        holds = expected.get(name, set())
        n = len(selection)
        (audit,) = table(name + "_audit", M)
        c = n * (n - 1) // 2
        require(
            tuple(int(audit[k]) for k in ("people", "pairs", "held", "targets"))
            == (n, c, len(holds), len(targets))
            and audit["roster_sha256"] == digest(OUT / "people.tsv"),
            "Audit " + name,
        )
        checked += c
        identity = table(name + "_identity", M)
        require(
            len(identity) == len(targets) + len(holds)
            and set(map(pair, identity)) == set(targets) | holds
            and all(
                int(r["autosomes"]) == 22
                and ((float(r["maximum"]) <= 0.65) == (r["status"] == "hold") == (pair(r) in holds))
                for r in identity
            ),
            "Identity " + name,
        )
        require(
            [int(r["chrom"]) for r in table(name + "_centers", M)] == list(range(1, 23)),
            "Autosomes",
        )
        tests.check_screen(name, selection, targets, holds, M, omit18=True)
    require(checked == 212582, "Identity panels")
    checks = table("controls")
    require(
        len(checks) == 64
        and all(r["lead"] == r["stable_lead"] == "1" for r in checks if r["fit"] != "local")
        and Counter((r["role"], r["lead"], r["stable_lead"]) for r in checks if r["fit"] == "local")
        == {
            ("siblings", "1", "1"): 3,
            ("siblings", "1", "0"): 1,
            ("second_or_third", "1", "1"): 1,
            ("second_or_third", "1", "0"): 1,
            ("second_or_third", "0", "0"): 2,
        },
        "Control sensitivity",
    )


def census():
    people = {r["master_id"]: r for r in table("people")}
    check_people(people)
    require(
        len(table("people")) == 837
        and table("additions") == [people[p] for p in sorted(ADD)]
        and all(
            all(people[r["master_id"]][k] == v for k, v in r.items())
            for r in read(UNION / "people.tsv")
        ),
        "Preserve historical roster",
    )
    network(people)
    scoring(people)
    with TemporaryDirectory() as tmp:
        write(Path(tmp), "plan", plan(people))
        identical(Path(tmp), ["plan.tsv"])
    requested = {p for p in combinations(sorted(people), 2) if set(p) & ADD}
    for n in ("plan", "branches", "review"):
        rows = table(n)
        require(set(map(pair, rows)) == requested and len(rows) == 4170, n)
    main, alt = table("review"), table("sensitivity")
    require(
        len(alt) == 2220 and len({(r["fit"], pair(r)) for r in main + alt}) == 6390, "Panel repeats"
    )
    require(
        Counter(r["status"] for r in main)
        == dict(scored=4127, unavailable=30, low_overlap=8, damage=5)
        and {r["other"] for r in main if r["status"] == "unavailable"} == TARREGA
        and {r["other"] for r in main if r["status"] == "damage"} == {"DA27"},
        "Disposition",
    )
    require(
        all(
            all(
                r[f] == ("0" if r["status"] == "scored" else "NA")
                for f in ("trigger", "lead", "joint", "recurrent", "stable_lead")
            )
            for r in main + alt
        ),
        "Review leads",
    )
    require(
        sum(r["wider"] == "1" for r in main) == 4
        and {r["other"] for r in table("weaker") if len(r["passing_fits"].split(",")) >= 3}
        == {"RISE408", "I16536"},
        "Weaker results",
    )
    cases = [r for r in main if r["other"] in CASE]
    require(
        len(cases) == 35
        and all(
            r["status"] == "scored" and r["mt_match"] == r["Y_match"] == ".." and r["wider"] == "0"
            for r in cases
        ),
        "Study 24",
    )
    near = [r for r in main if float(r["source_gap"]) <= 280]
    require(
        len(near) == 931
        and sum(r["status"] == "scored" for r in near) == 929
        and sum(float(r["source_gap"]) == 0 for r in near) == 484,
        "Chronology",
    )
    require(
        len(table("matches")) == 176
        and sum(float(r["source_gap"]) <= 280 for r in table("matches")) == 46,
        "Shared branches",
    )
    for system, count, match in [("mt", 139, ("I4517", "I6428")), ("Y", 35, ("ASH087", "I2923"))]:
        found = [r for r in table("branches") if r[system + "_match"] != ".."]
        require(
            len(found) == count + 1
            and [pair(r) for r in found if r[system + "_match"] == "exact"] == [match]
            and all(
                r[system + "_a_use"] in ("tree", "label")
                and r[system + "_b_use"] in ("tree", "label")
                and r[system + "_branch"] != ".."
                for r in found
            ),
            "Eligible " + system + " observations",
        )
    return people


def parse(text):
    if text == "..":
        return {}
    return {b: tuple(map(int, x.split("/"))) for b, x in (s.split(":") for s in text.split(","))}


def consensus(counts):
    votes = {k: sum(v) for k, v in counts.items()}
    n = sum(votes.values())
    if n >= 3 and max(votes.values()) * 5 >= 4 * n:
        return max(votes, key=votes.get)
    return ".."


def maternal():
    rows = table("mt_sites")
    people = ("ASH2-3", "I18481", "I18481.1240K")
    summary = table("mt_summary")
    require(
        [(r["person"], int(r["aligned_reads"]), int(r["robust_snps"])) for r in summary]
        == list(zip(people, (215, 94663, 84889), (166, 16558, 14681))),
        "Coverage",
    )
    for r in rows:
        a, b = [parse(r[s]) for s in ("trim3", "trim5")]
        require(
            [sum(map(sum, x.values())) for x in (a, b)] == [int(r["depth3"]), int(r["depth5"])],
            "Depth",
        )
        call = consensus(a) if consensus(a) == consensus(b) else ".."
        require(
            call == r["robust"]
            and (r["both_strands"] == "1") == bool(call != ".." and all(b[call]))
            and r["outcome"]
            == ("uncalled" if call == ".." else "derived" if call == r["target"] else "other"),
            "Maternal base",
        )
    for k in people:
        child = [r for r in rows if r["person"] == k and r["branch"] in PATH]
        require(
            len(child) == 8
            and {int(r["position"]) for r in child} == I1C
            and all(r["change"] == "transition" for r in child),
            "Branch substitutions",
        )
        if k == "ASH2-3":
            require(
                all(r["robust"] == ".." for r in rows if r["person"] == k)
                and {r["marker"]: r["trim5"] for r in child if int(r["depth5"])}
                == {"16264T": "C:2/0", "16270T": "C:1/0"},
                "Infant observations",
            )
        else:
            require(
                all(
                    r["both_strands"] == "1"
                    and r["outcome"] == ("other" if r["marker"] == "6267A" else "derived")
                    for r in rows
                    if r["person"] == k and r["branch"] in ("I1", *PATH)
                ),
                "Noratus control",
            )
    require(
        [r["trim5"] for r in rows if r["marker"] == "6267A"] == ["..", "G:141/96", "G:100/68"],
        "6267",
    )
    usable = [
        r
        for r in table("infant_reads")
        if r["marker"] in ("16264T", "16270T")
        and min(int(r["mapq"]), int(r["baseq"])) >= 30
        and int(r["end_distance"]) >= 5
    ]
    require(
        len(usable) == 3
        and {r["library"] for r in usable} == {"ASH002", "ASH003"}
        and len({(r["start"], r["end"], r["strand"]) for r in usable}) == 2,
        "Distinct fragments",
    )
    shared = table("mt_shared")
    require(
        len(shared) == 166
        and sum(int(r["both_strands"]) for r in shared) == 163
        and all(
            r["infant"]
            == r["noratus"]
            == r["rcrs"]
            == consensus(parse(r["infant_counts"]))
            == consensus(parse(r["noratus_counts"]))
            for r in shared
        ),
        "Shared reference bases",
    )


def independent(folder, tmp):
    """Use a pileup independent of the aligned-pairs traversal at the eight test sites."""
    import pysam

    extract(folder, tmp / "capture.bam")
    for person, path in (
        ("I18481", folder / "I18481.MT.bam"),
        ("ASH2-3", folder / "ASH2-3.bam"),
        ("I18481.1240K", tmp / "capture.bam"),
    ):
        tally = defaultdict(lambda: defaultdict(set))
        with pysam.AlignmentFile(path, "rb") as bam:
            for col in bam.pileup(
                stepper="nofilter", min_base_quality=0, compute_baq=False, max_depth=100000
            ):
                pos = col.reference_pos + 1
                if col.reference_name not in ("MT", "chrMT") or pos not in I1C:
                    continue
                for readback in col.pileups:
                    read0 = readback.alignment
                    q = readback.query_position
                    if (
                        q is None
                        or read0.flag & 0xF04
                        or read0.mapping_quality < 30
                        or read0.query_qualities[q] < 30
                    ):
                        continue
                    if (
                        min(q, read0.query_length - 1 - q) < 5
                        or read0.query_sequence[q] not in "ACGT"
                    ):
                        continue
                    tally[pos][read0.reference_start, read0.reference_end, read0.is_reverse].add(
                        read0.query_sequence[q]
                    )
        for r in table("mt_sites"):
            if r["person"] != person or r["branch"] not in PATH:
                continue
            counts = Counter(
                (next(iter(v)), fragment[2])
                for fragment, v in tally[int(r["position"])].items()
                if len(v) == 1
            )
            got = {b: (counts[b, False], counts[b, True]) for b, s in counts}
            require(got == parse(r["trim5"]), "Alternate pileup " + person + " " + r["marker"])


def verify(
    archive=None, registry=None, builder=None, folder=None, tree=None, table_s1=None, arc=None
):
    sources()
    people = census()
    maternal()
    print(
        "Verified 85 profiles, 4,170 distinct comparisons, 2,220 alternate fits, 64 control and case tests, "
        "176 shared branches, 41 replay hashes and three mitochondrial read sets.",
        flush=True,
    )
    with TemporaryDirectory() as td:
        tmp = Path(td)
        if arc:
            from roster import sheet

            info = next(r for r in table("inputs") if r["input_id"].startswith("DataS1("))
            require(digest(arc) == info["sha256"], "Southern Arc Data S1")
            sample = next(r for i, r in sheet(arc.read_bytes()) if i == 117)
            require(
                sample["A"] == "I18481"
                and sample["C"].startswith("P5810; Noratus; Tomb 1")
                and sample["Z"] == people["I18481"]["mt"] == "I1c1a",
                "Published maternal assignment",
            )
            print("Confirmed the original Noratus label in Data S1, row 117.", flush=True)
        if archive:
            assemble(archive, tmp)
            identical(tmp, ["additions.tsv", "people.tsv", "plan.tsv"])
            print("Archive selection and planned pairs reproduced.", flush=True)
        if builder or registry:
            require(builder and registry, "Supply the registry and Discovery together")
            run(OUT, registry, builder, tmp / "network")
            identical(tmp / "network", NETWORK)
            print("Reconstructed the historical network and all lineage comparisons.", flush=True)
        if folder:
            require(tree is not None, "Supply --tree with --folder")
            fetch(folder, True)
            require(digest(tree) == digest(folder / "mt.xml"), "Tree snapshot")
            if table_s1 and registry:
                write(tmp, "inputs", manifest(folder, registry, table_s1))
                write(tmp, "publication", publication(people, table_s1, folder))
                identical(tmp, ["inputs.tsv", "publication.tsv"])
            independent(folder, tmp)
            print(
                "Independent pileups agree at the eight test sites in all three alignments.",
                flush=True,
            )
            compare(folder, tree, tmp)
            identical(tmp, [n + ".tsv" for n in MT_FILES])
            print("Recomputed all mitochondrial outputs.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("archive", "registry", "builder", "folder", "tree", "table_s1", "arc"):
        cli.add_argument("--" + name, type=Path)
    verify(**vars(cli.parse_args()))
