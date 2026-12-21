"""Reconstruct the Xigao cohort and compare reported maternal branches in Discovery."""
import argparse
from collections import Counter
from itertools import product
from pathlib import Path
import subprocess
import sys
from xml.etree import ElementTree as ET
import zipfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path[:0] = [str(ROOT / "21_lineage_branches"), str(ROOT / "24_beniamin_noratus/merged")]
from study import NETWORKS, sha, table, write, require
from cohort_merged import GRAPH, RELEASE, TREES, registry

TOOL = "9918977b19a82bdccd97ec60a1e3246dcb81660a"
ROSTER = ROOT / "24_beniamin_noratus/merged/outputs/people.tsv"
COV = TREES.with_name("coverage.tsv")
CALENDAR = ROOT / "22_network_sweep/outputs/calendar.tsv"
HELD = {"GRO021.TW", "RKF074.AG"}
PAPER = "https://doi.org/10.1016/j.celrep.2026.118122"
BASE = "1-s2.0-S2211124726012015-mmc"
BOOKS = {
    2: "3d09c241c39e2b264f50bc3c5e46b1740badfc1d2b4aee1143604eb3a6abff86",
    3: "462a7219532e3a2371b958492bf2c4f5b25a1868b72aa4a58138d0c32903a770",
    5: "050910d9a5c99a6ec2c213d643575a5979cdb659acf29742090deecf799d8b15",
}
PINNED = {
    CALENDAR: "c269c1d6451a6648694e2aa12300afecc3ff122710db4730a1a0c679cc3caa08",
    ROSTER: "8214cc838a6b1528bc6616d942ce9348385cb7a302f991a250fb99ab7c9badce",
    TREES: "46444df248d05b4492c80dcf46a9c8b5bf25cac8f83f1986bb33808cb5e7b377",
    COV: "e502efb8a217be08dc8f04e9dbaf90a168ef29385d89069766cccd620ab2c155",
}
NA = ".."


def item(file, source, expected, key=None):
    require(sha(file) == expected, f"Check source {file.name}")
    return dict(input_id=key or file.name, public_source_accession=source,
                size_bytes=file.stat().st_size, sha256=expected)


def workbook(file):
    """Read worksheet 1 of the three pinned workbooks, preserving blank columns."""
    with zipfile.ZipFile(file) as z:
        strings = ["".join(t.text or "" for t in s.findall(".//{*}t"))
                   for s in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        for row in ET.fromstring(z.read("xl/worksheets/sheet1.xml")).findall(".//{*}row"):
            if int(row.get("r")) < 3:
                continue
            cells = {}
            for c in row.findall("{*}c"):
                value = c.findtext("{*}v")
                if value:
                    cells[c.get("r").rstrip("0123456789")] = (
                        strings[int(value)] if c.get("t") == "s" else value
                    ).strip()
            if cells.get("A"):
                yield cells


def paper(folder, inputs, out):
    books = {}
    for i, h in BOOKS.items():
        name = f"{BASE}{i}.xlsx"
        url = "https://ars.els-cdn.com/content/image/" + name
        inputs.append(item(folder / name, url, h))
        books[i] = list(workbook(folder / name))
    context = {r["A"]: r for r in books[2] if r["D"] == "Northern Song"}
    qc = {r["A"]: r for r in books[3] if r.get("Z") == "Shandong_XG_NSong"}
    require(context.keys() == qc.keys() == {"LX_8", "LX_9"}, "Cohort")
    queries = {}
    for k, r in sorted(context.items()):
        q = qc[k]
        require(r["H"] == "Xigao" and q["Y"] == "included in this study" and q["K"] == "NA", k)
        queries[k] = dict(person=k, grave=r["B"], site=r["H"], period=r["D"], early=960,
                          late=1127, sex=q["T"], mt=q["I"], y=NA, depth=q["O"],
                          reported_1240k=q["Q"], mt_reads=q["G"], mt_likelihood=q["J"])
    write(out / "queries.tsv", queries.values())
    within = []
    for r in books[5]:
        members = r["A"].split(",")
        if queries.keys() & set(members):
            within.append(dict(pair=r["A"], reported=r["B"], p0_mean=r["C"],
                               overlap=r["D"], kinship=r["E"]))
    require(sum(set(r["pair"].split(",")) == queries.keys() for r in within) == 1, "S4")
    write(out / "within_site.tsv", within)
    return queries


def setup(release, tool, inputs):
    def git(*args):
        return subprocess.check_output(["git", "-C", tool, *args])

    require(not git("diff", "--name-only", TOOL, "--", "genetic_network")
            and not git("ls-files", "--others", "--exclude-standard", "--", "genetic_network"),
            "Toolkit code")
    primary, _ = registry(release)
    for name, h in [("checksums.tsv", RELEASE), ("merged.jsonl", GRAPH)]:
        inputs.append(item(release / name, "genetic-networks " + RELEASE, h))
    for path, value in PINNED.items():
        inputs.append(item(path, "adna-cross-site-kinship f08fa8a", value, str(path.relative_to(ROOT))))
    # Carry through provenance for release metadata. No AADR genotype file is read.
    inputs.extend(table(ROSTER.with_name("inputs.tsv"))[:2])
    roster = {r["genetic_id"]: r for r in table(ROSTER) if r["networks"] != NA}
    require(roster.keys() == primary.keys() and len({r["master_id"] for r in roster.values()}) == 763,
            "Unique historical people")
    require(HELD == {r["person"] for r in table(CALENDAR) if r["kind"] == "hold"}, "Date holds")
    for k, r in roster.items():
        m = primary[k]
        require(m["date"] == r["date"] and r["master_id"] == m["master_id"]
                and set(m["networks"]) == set(r["networks"].split(","))
                and (k in HELD or int(r["early"]) <= int(r["late"])), k)
        require(r["master_id"] not in {"LX_8", "LX_9"} and
                "xigao" not in r["locality"].lower(), "Review study overlap")
    sys.path.insert(0, str(tool.resolve()))
    return roster


def extended(release, queries, folder, inputs):
    from genetic_network.model import Panel
    from genetic_network.lineages import read
    from genetic_network.lineages.evidence import Evidence, digest
    from genetic_network.lineages.projection import project, projection_header

    merged = Panel.read(release / "merged.jsonl")
    mapping = read(release / "context/merged/lineages.jsonl")
    sources = {n: (Panel.read(release / f"{n}.jsonl"), read(release / f"context/{n}/lineages.jsonl"))
               for n in NETWORKS}
    old = Evidence(merged, mapping, sources)
    ref = read(TREES)
    require(merged.digest == GRAPH and len(old.observations) == len(old.calls) == 1158
            and sum(map(len, old.origins.values())) == 1165 and not merged.reserved
            and digest(old.observations) == ref[0]["observations_sha256"], "Original calls")
    project(merged, old, [projection_header(merged, old), *ref[1:]])

    # No year-based direction filter uses the computational midpoint.
    header = dict(kind="panel", name="Xigao", schema=1, build="GRCh37", min_cm="4")
    people = [dict(kind="person", id=k, master_id=k, site=q["site"], date="960-1127 CE",
                   mean_ce="1043.5", assay="Shotgun", reserved=False, root=False, review="published")
              for k, q in queries.items()]
    xigao = Panel([header, *people])
    panel = Panel([dict(header, name="Xigao and primary historical profiles"),
                   *merged.people.values(), *(dict(r, networks=["xigao"]) for r in people)])
    calls = [dict(kind="observation", system="mt", assay="Shotgun", method="archive", person=k,
                  branch=q["mt"], source=PAPER + " Table S2", source_sha256=BOOKS[3],
                  id=k + "/mt", resolution="published mtDNA label", tree=None, version=None,
                  support="reported", flags=[]) for k, q in queries.items()]
    sources["xigao"] = xigao, [dict(kind="lineages", schema=1, release=xigao.digest), *calls]
    updated = [dict(mapping[0], release=panel.digest),
               *(dict(r, target_release=panel.digest) for r in mapping[1:]),
               dict(kind="mapping", network="xigao", source_release=xigao.digest,
                    target_release=panel.digest, people={k: k for k in queries},
                    source=PAPER + " Table S1", source_sha256=BOOKS[2])]
    ev = Evidence(panel, updated, sources)
    require(ev.holds == old.holds == {("IRN23.TW", "IRN25.TW")} and len(ev.calls) == 1160
            and len(ev.people) == 765 and old.observations.keys() <= ev.observations.keys(),
            "Temporary comparison")
    tree = next(r for r in ref if r["kind"] == "tree" and r["system"] == "mt")
    inputs.append(item(folder / "mt.xml", tree["source"], tree["source_sha256"]))
    root = ET.parse(folder / "mt.xml").find("haplogroup")
    parent = {c.get("name"): n.get("name") for n in root.iter("haplogroup")
              for c in n.findall("haplogroup")}
    parent[root.get("name")] = None
    require(all(parent[k] == v for k, v in tree["parents"].items()), "Tree paths")
    mtmap = next(r for r in ref if r["kind"] == "project" and r["system"] == "mt")
    for k, q in queries.items():
        node = q["mt"]
        (key,) = ev.calls[k, "mt"]
        mtmap["observations"][key] = node
        while node:
            tree["parents"][node] = parent[node]
            node = parent[node]
    project(panel, ev, [projection_header(panel, ev), *ref[1:]])
    require(all(ev.projected[k] == v for k, v in old.projected.items())
            and len(ev.projected) == len(old.projected) + 2, "Preserved projection")
    return ev, tree["parents"]


def assess(roster, queries, ev, parent, out):
    from genetic_network.lineages.search import comparison
    from genetic_network.lineages.evidence import POSITIVE, compare

    def key(who):
        (k,) = ev.calls[who, "mt"]
        return k

    def path(label):
        names = []
        while label:
            names.append(label)
            label = parent[label]
        return names

    def both(a, b):
        raw = comparison(ev, key(a), key(b), True)
        tree = comparison(ev, key(a), key(b), False)
        back = comparison(ev, key(b), key(a), False)
        require(tree["shared"] == back["shared"] and
                {"ancestor": "descendant", "descendant": "ancestor"}.get(tree["state"], tree["state"])
                == back["state"], "Reciprocal test")
        return raw["state"], tree["state"], tree["shared"] or NA

    controls = []
    for a, b, expected in [("I21108.AG", "I20702.AG", "same_branch"),
                           ("I24581.AG", "I24531.AG", "descendant")]:
        label, state, shared = both(a, b)
        require(state == expected and (label == "same_label") == (expected == "same_branch"), a)
        controls.append(dict(a=a, b=b, exact=label, tree=state, shared=shared))
    original = ev.projected[key("I21108.AG")]
    require(compare(original, dict(original, flags=["test"]), ev.projection_trees)[0]
            == "unresolved", "Flag control")
    # Test two distinct descendants under the same intermediate node.
    siblings = [dict(original, branch=name) for name in ("G2a2", "G2a5")]
    require(compare(*siblings, ev.projection_trees)[0] not in POSITIVE, "Sibling control")
    write(out / "controls.tsv", controls)
    coverage = {r["person"]: r for r in table(COV) if r["system"] == "mt"}
    require(coverage.keys() == roster.keys(), "mtDNA observation coverage")
    write(out / "paths.tsv", [dict(branch=b, path=">".join(path(b))) for b in sorted(
        {r["label"] for r in coverage.values() if r["state"] == "mapped"} |
        {q["mt"] for q in queries.values()})])
    people = []
    for k, r in sorted(roster.items()):
        c = coverage[k]
        observed = ev.observations[key(k)]
        require(c["key"] == key(k) and (observed["branch"] or NA) == c["label"]
                and (key(k) in ev.projected) == (c["state"] == "mapped"), "Call " + k)
        lo, hi = int(r["early"]), int(r["late"])
        gap = NA if k in HELD else max(0, 960-hi, lo-1127)
        people.append(dict(person=k, master_id=r["master_id"], panels=r["networks"],
                           country=r["country"], locality=r["locality"], sex=r["sex"],
                           date=r["date"], early=NA if k in HELD else lo,
                           late=NA if k in HELD else hi, basis=r["basis"], gap_years=gap,
                           inside=NA if k in HELD else int(960 <= lo and hi <= 1127),
                           mt=c["label"], status=c["state"]))
    write(out / "people.tsv", people)
    write(out / "overlap.tsv", [r for r in people if not r["gap_years"]])
    pairs = []
    for a, r in product(queries, people):
        b = r["person"]
        require(tuple(sorted((a, b))) not in ev.holds, "Hold")
        exact, state, shared = both(a, b)
        pairs.append(dict(query=a, person=b, mt_query=queries[a]["mt"], mt_target=r["mt"],
                          eligibility=r["status"], literal=exact, tree=state, shared=shared,
                          match=int(state in POSITIVE), gap_years=r["gap_years"]))
    write(out / "comparisons.tsv", pairs)
    result = []
    candidates = []
    for a in queries:
        for band, lower, upper in [("all", -1, 1000000), ("hold", -1, -1), ("overlap", 0, 0),
                                   ("1-100", 1, 100), ("101-280", 101, 280),
                                   ("over_280", 281, 1000000)]:
            group = [p for p in pairs if p["query"] == a and
                     lower <= (-1 if p["gap_years"] == NA else p["gap_years"]) <= upper]
            counts = Counter(p["eligibility"] for p in group)
            result.append(dict(query=a, years=band, people=len(group), missing=counts["missing"],
                               flagged=counts["flagged"], literal_only=counts["unmapped"],
                               projected=counts["mapped"],
                               exact=sum(p["literal"] == "same_label" for p in group),
                               total=sum(p["match"] for p in group)))
        separate = [p for p in pairs if p["query"] == a and not p["match"] and p["shared"] != NA]
        deepest = max(len(path(p["shared"])) for p in separate)
        for p in pairs:
            if p["query"] != a:
                continue
            if p["match"] or (p["shared"] != NA and len(path(p["shared"])) == deepest):
                target = roster[p["person"]]
                candidates.append(dict(**p, category="compatible" if p["match"] else "separate",
                                       date=target["date"], site=target["locality"],
                                       country=target["country"]))
    write(out / "review.tsv", candidates)
    write(out / "summary.tsv", result)
    hits = {(p["query"], p["person"]) for p in pairs if p["match"]}
    require(hits == {("LX_8", "ASH033.AG"), ("LX_9", "KFJ036.AG")}, "Review read targets")
    print(len(pairs), "direct pairs,", len(hits), "nested labels")


def run(folder, release, tool, out):
    from maternal import inspect

    out.mkdir(parents=True, exist_ok=False)
    inputs = []
    queries = paper(folder, inputs, out)
    roster = setup(release, tool, inputs)
    ev, parent = extended(release, queries, folder, inputs)
    assess(roster, queries, ev, parent, out)
    inspect(folder, inputs, out)
    write(out / "inputs.tsv", inputs)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("folder", "release", "tool", "out"):
        p.add_argument("--" + name, required=True, type=Path)
    run(**vars(p.parse_args()))
