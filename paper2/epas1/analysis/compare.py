"""Reconcile archived pair observations with Wang et al., Tables S1 and S21.

Use Genetic Pattern Atlas 22b4e6b272020d68c4c9e78d002176834b626201.
Supply its frozen atlas-catalog store, the verified complete 45-panel folder
and the original sciadv.add5582_supplementary_tables.zip (PMC10022901).
Only the panel's public marker and sample metadata are used.
"""

import argparse
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import struct
from string import ascii_uppercase
from types import SimpleNamespace
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from pattern_atlas import PatternVertex
from pattern_atlas.models.recognition import extract_rare_clusters
from pattern_atlas.projections import MISSING, SCALE, Projections

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
STUDY = ROOT / "73_regional_lineage_markers" / "outputs"
REGIONAL = STUDY / "regional_mini_y_catalog.tsv"
ENDPOINTS = HERE.parents[1] / "research" / "10_endpoint_pairs.tsv"
PANELS = ROOT / "64_global_coverage_expansion"
LOCAL = {
    "05_east_asia_tibet_sw": "c7e7b243bb63e73f2f908daf217430e19a4de28083269edae06aefa320a57ec2",
    "07_south_asia_himalayas": "6c8751a0cecf2c6e154c9cfa400896e25941a21e7756748ffe1697126d51bdd1",
}
KEY = "rcl_25978aeb469536e4"
INDEX = ("C4783_C202", "CSP147")
EUROPE = ("Vestonice16", "R1289")
FOUR = INDEX + EUROPE
WANG = "cb66bf7a7d49d3d4fbd3ed9fed499a93ef9b6358b12f68f4df4219fdde69d5e5"
COLUMNS = ascii_uppercase[2:22]


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(folder, name, rows):
    with (folder / name).open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def sources(args):
    pins = {x["input_key"]: x["sha256"] for x in read(STUDY / "inputs.tsv")}
    records = []

    def check(path, source, expected):
        with path.open("rb") as f:
            actual = hashlib.file_digest(f, "sha256").hexdigest()
        if actual != expected:
            raise ValueError(f"Digest mismatch for {path.name}")
        records.append(dict(file=path.name, source=source, sha256=actual))

    check(REGIONAL, "Study 73", "ad3d0f824cf01c1e9eaf0882bd1c384d1522728e49104a23c8988649dfdb755b")
    check(ENDPOINTS, "Paper 2, comparison 10", "c3bd2d5ef9369d445a07da00355eef1832028f9e20512a3300876439396cf061")
    check(args.wang, "doi:10.1126/sciadv.add5582 tables S1, S21", WANG)
    for name, digest in LOCAL.items():
        check(PANELS / name / "outputs/people.tsv", "Study 64 " + name, digest)
    check(args.panel / "markers.snp", "AADR v66.p1 doi:10.7910/DVN/FFIDCW", pins["bundle_markers.snp"])
    check(args.panel / "merge_manifest.tsv", pins["genetic_networks_collection"], pins["bundle_merge_manifest.tsv"])
    check(args.panel / "panel.tsv", pins["genetic_networks_collection"], pins["bundle_panel.tsv"])
    manifest = args.store / "manifest.json"
    check(manifest, "Genetic Pattern Atlas, atlas-catalog", pins["atlas_catalog_manifest"])
    meta = json.loads(manifest.read_text())
    assert meta["metadata"]["source_collection"] == pins["genetic_networks_collection"]
    for rec in meta["files"]:
        if rec["file"] in {"person_registry.jsonl.gz", "pattern_vertices.jsonl.gz", "projections.zip"}:
            check(args.store / rec["file"], "atlas-catalog", rec["sha256"])
    return records


def wang_tables(path):
    with ZipFile(path) as bundle:
        book = bundle.read(next(f for f in bundle.namelist() if f.endswith(".xlsx")))
    with ZipFile(io.BytesIO(book)) as z:
        sheets = [x.get("name") for x in ET.fromstring(z.read("xl/workbook.xml")).findall(".//{*}sheet")]
        strings = ["".join(t.itertext()) for t in ET.fromstring(z.read("xl/sharedStrings.xml"))]

        def sheet(name):
            i = sheets.index(name) + 1
            doc = ET.fromstring(z.read(f"xl/worksheets/sheet{i}.xml"))
            rows = {}
            for r in doc.findall(".//{*}row"):
                row = {}
                for c in r.findall("{*}c"):
                    v = c.find("{*}v")
                    if v is not None:
                        row[c.get("r").rstrip("0123456789")] = strings[int(v.text)] if c.get("t") == "s" else v.text
                rows[int(r.get("r"))] = row
            return rows

        sites = {r["A"]: r for i, r in sheet("ST1").items() if i > 3 and "A" in r}
        table = sheet("ST21")
        cases = [dict(r, row=i) for i, r in table.items() if i > 6 and r.get("B")]
        assert len(cases) == len({r["B"] for r in cases}) == 123
        return sites, cases, table[3], table[4], table[5]


def interval(bp):
    if 46550132 <= bp <= 46600661:
        return "core"
    if 46657114 <= bp <= 46808047:
        return "downstream"
    return "other"


def load_observations(folder, wanted):
    with gzip.open(folder / "person_registry.jsonl.gz", "rt") as f:
        people = {x["person_id"]: x for x in map(json.loads, f)}
    with gzip.open(folder / "pattern_vertices.jsonl.gz", "rt") as f:
        vertices = {x["vertex_id"]: PatternVertex.from_dict(x) for x in map(json.loads, f)
                    if x["builder"] in ("rare_pair", "short_ld")}
    archive = SimpleNamespace(vertices=vertices, person_roles={k: x["split_role"] for k, x in people.items()})
    cluster, = [c for c in extract_rare_clusters(archive) if c.cluster_id == KEY]
    projections = Projections(folder / "projections.zip", archive)
    idx = {p: i for i, (p, _) in enumerate(projections.people) if p in wanted}
    states = {p: {} for p in idx}
    n = len(people)
    with ZipFile(projections.path) as z:
        for vertex, (a, b) in zip(cluster.vertex_ids, cluster.pair_local_indices, strict=True):
            group, column = projections.location[vertex]
            block = z.read(str(group))
            pair = (int(cluster.bps[a]), int(cluster.bps[b]))
            for p, i in idx.items():
                count = struct.unpack_from("<H", block, 2 * i)[0]
                score = struct.unpack_from("<H", block, 2 * (n * column + i))[0]
                assert (count < 2 and score == MISSING) or (count == 2 and score in (0, SCALE))
                states[p][pair] = "match" if score == SCALE else "observed" if count == 2 else "missing"
    assert all(len(row) == 98 for row in states.values())
    return cluster, people, dict(projections.people), states


def positions(path, cluster, labels, common, tibetan):
    cols = dict(zip(cluster.cols, cluster.minor_draws, strict=True))
    meta = {}
    by_id = {labels[k]: k for k in COLUMNS}
    # S21 includes seven transversions. Its transitions are outside this
    # search on either strand. A zero dosage denotes the second map allele.
    tv = {k for k in COLUMNS if set((common[k], tibetan[k])) not in ({"A", "G"}, {"C", "T"})}
    with path.open() as f:
        for i, line in enumerate(f):
            if i not in cols:
                continue
            name, chrom, _, pos, a, b = line.split()
            bp = int(pos)
            assert chrom == "2" and set((a, b)) not in ({"A", "G"}, {"C", "T"})
            k = by_id.get(name, by_id.get(f"snp_2_{bp}", "."))
            if k != ".":
                assert (common[k], tibetan[k]) == (a, b)
            meta[bp] = dict(position=bp, marker=name, interval=interval(bp), wang_column=k,
                            minor=b if cols[i] == 0 else a)
    assert sorted(meta) == list(cluster.bps) and len(meta) == 20
    assert {m["wang_column"] for m in meta.values()} - {"."} == tv and len(tv) == 7
    return meta, tv


def counts(pairs, obs):
    return (sum(obs[x] != "missing" for x in pairs), sum(obs[x] == "match" for x in pairs))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--store", type=Path, required=True)
    ap.add_argument("--wang", type=Path, required=True)
    ap.add_argument("--panel", type=Path, required=True, help="Verified 45-panel bundle (metadata only)")
    ap.add_argument("--out", type=Path, default=HERE / "outputs")
    args = ap.parse_args()
    inputs = sources(args)
    sites, cases, labels, common, tibetan = wang_tables(args.wang)
    cl, people, assays, states = load_observations(args.store, {r["B"] for r in cases} | set(FOUR))
    roster = {r["genetic_id"]: r for r in read(args.panel / "panel.tsv")}
    assert len(people) == 13152 and all(roster[g]["master_id"] == p for p, g in assays.items())
    markers, excluded = positions(args.panel / "markers.snp", cl, labels, common, tibetan)
    representatives = {}
    for p, record in sorted(people.items()):
        representatives.setdefault((record["split_role"], record["family_unit"]), p)
    reps = set(representatives.values())
    assert len(reps) == 8273 + 3915 and reps.issuperset(FOUR)
    all_pairs = sorted(states[INDEX[0]])
    for suffix, people_pair in ((":h2", INDEX), (":h1", EUROPE)):
        key = KEY + suffix
        reg, = [r for r in read(REGIONAL) if r["hap_id"] == key]
        expected, = [r for r in read(ENDPOINTS) if r["hap_id"] == key]
        assert tuple(reg["held_reg_" + t].split("|")[0] for t in ("earliest", "latest")) == people_pair
        left, right = (states[p] for p in people_pair)
        joint = [x for x in all_pairs if "missing" not in (left[x], right[x])]
        same = [x for x in joint if left[x] == right[x] == "match"]
        assert (len(joint), counts(all_pairs, left)[1], counts(all_pairs, right)[1], len(same)) == tuple(
            int(expected[k]) for k in ("jointly_callable_pairs", "early_matches", "late_matches", "shared_pairs"))
        assert (",".join(map(str, sorted({p for x in same for p in x}))) or ".") == expected["shared_pair_positions_grch37"]

    shared = {x for x in all_pairs if all(states[p][x] == "match" for p in INDEX)}
    separate = {x for x in shared if all(markers[b]["wang_column"] == "." for b in x)}
    across = {x for x in separate if {interval(b) for b in x} == {"core", "downstream"}}
    assert {interval(b) for x in shared for b in x} == {"core", "downstream"}
    pair_rows = [dict(left=x[0], right=x[1], **{p: states[p][x] for p in FOUR},
                      shared=int(x in shared), separate=int(x in separate), across=int(x in across))
                 for x in all_pairs]
    for bp, marker in markers.items():
        for p in FOUR:
            marker[p] = sum(bp in x and state == "match" for x, state in states[p].items())
    rows, reads = [], []
    for row in cases:
        p = row["B"]
        if p in INDEX:
            assert sites[p]["B"] == row["A"]
            for kind, keep in (("full", COLUMNS), ("outside_cluster", set(COLUMNS) - excluded)):
                values = [list(map(int, row[k].split(","))) for k in keep]
                a, b = map(sum, zip(*values, strict=True))
                if kind == "full":
                    assert a+b == int(row["X"]) and row["W"] == f"{a},{b}"
                reads.append(dict(person=p, sites=kind, n=len(keep), tibetan=b, alternative=a))
        probs = [float(row[k]) if row[k] != "NA" else 0.0 for k in ("Z", "AA", "AB")]
        entry = dict(sheet_row=row["row"], person=p, site=row["A"],
                     copies=probs.index(max(probs)) if max(probs) >= 0.9 else "?",
                     subset="outside_roster", assay=".", date_ce=".")
        if p in states:
            person = roster[assays[p]]
            assert row["A"].casefold() in person["site"].casefold() and person["country"] in ("China", "Nepal")
            assert person["mean_ce"] and person["genetic_id"] == assays[p]
            split = people[p]["split_role"]
            subset = ("index" if p in INDEX else "relative" if p not in reps else
                      "discovery" if split == "catalog" else "test")
            entry.update(subset=subset, assay=assays[p], date_ce=person["mean_ce"])
        for label, pairs in (("all", shared), ("separate", separate), ("across", across)):
            observed, matches = counts(pairs, states[p]) if p in reps else (".", ".")
            entry[label + "_observable"] = observed
            entry[label + "_matches"] = matches
        codes = {"match": "+", "observed": "-", "missing": "."}
        entry["separate_in_pair_order"] = ("".join(codes[states[p][x]] for x in sorted(separate))
                                           if p in reps else ".")
        entry["all_in_pair_order"] = ("".join(codes[states[p][x]] for x in sorted(shared))
                                      if p in reps else ".")
        entry["cal_bp"] = sites.get(p, {}).get("C", ".")
        entry["altitude_m"] = sites.get(p, {}).get("G", ".")
        rows.append(entry)
    # The frozen family partition and the source kin annotations differ.
    testing = {r["person"] for r in rows if r["subset"] in ("test", "index")}
    local = {r["genetic_id"]: r for name in LOCAL for r in read(PANELS / name / "outputs/people.tsv")}
    related = {p: set() for p in testing}
    for person in testing:
        src = local[assays[person]]
        assert src["master_id"] == person
        for note in src["family_labels"].split(","):
            if note in ("..", ""):
                continue
            label, left, right = note.split(":")
            assert person in (left, right)
            if left in testing and right in testing:
                related[left].add(right)
                related[right].add(left)
    for r in rows:
        r["annotated_links_in_test"] = ",".join(sorted(related.get(r["person"], ()))) or "."
        r["date_source"] = local[r["assay"]]["date_type"] if r["person"] in testing else "."
    args.out.mkdir(parents=True, exist_ok=True)
    for name, data in (("inputs", inputs), ("pairs", pair_rows), ("markers", list(markers.values())),
                       ("reads", reads), ("series", rows)):
        write(args.out, name + ".tsv", data)


if __name__ == "__main__":
    main()
